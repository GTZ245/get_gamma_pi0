/*
  Systematic configuration: eid3
  Tight electron ID.

  IMPORTANT: The positive track-probability requirement is still not implemented because the uploaded code does not provide its MyTrack accessor or threshold.
*/
#include <math.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <TMath.h>
#include <TLorentzVector.h>
#include <TSystem.h>
#include <TFile.h>
#include <TTree.h>
#include <TH3D.h>
#include <TH2D.h>
#include <TH1D.h>
#include <TMatrixD.h>
#include <TNtuple.h>
#include <TF1.h>
#include <TRandom3.h>

#include "/direct/phenix+u/tongzhouguo/install/include/DileptonAnalysis/MyEvent.h"
#include "/direct/phenix+u/tongzhouguo/install/include/DileptonAnalysis/Reconstruction.h"
#include "dc_dead_map.h"

using namespace std;
using namespace DileptonAnalysis;

static const double PI = 3.14159;
static const double Me = 0.000510998918;  // Particle Data Group 7-25-2004
static const double Me2 = Me*Me;
static const double c = 299792458;

const double DCENTERCUT = 10; // RICH ghost cut
const double PC1_DPHI_CUT = 0.02, PC1_DZ_CUT = 0.5; // PC1 ghost cut
const int centbin = 4;
const double DZED_CUT = 4;
const double ELE_PT_MIN = 0.30;
const double ELE_EOP_MIN = 0.8;
const double ELE_EOP_MAX = 1.0e9;
const int ELE_N0_MIN = 4;
const double ELE_EMCDZ_MAX = 10;
const double ELE_EMCDPHI_MAX = 0.03;
const double RPAIR_LO = 1;
const double RPAIR_HI = 29;
const double PHOTON_ESCALE = 1.00;

float ecore_cut = 0.4;
float chi2_cut = 3;
double bbcz_cut_val = 10;
const double bbcq_cut_val = 1800;

float EMCMAP[8][48][96];
const double POOLD = 50; // pool depth
const double POOLD_EE = 5; // smaller pool depth for mixed-event ee background

TH1F* h_nevents;

TH2F* fg2d_eemass_reco_dzed[centbin];
TH2F* bg2d_eemass_reco_dzed[centbin];
TH2F* fg2d_eegmass_reco_dzed[centbin];
TH2F* bg2d_eegmass_reco_dzed[centbin];
double getDcenter(double phi1, double z1, double phi2, double z2){
  double dcenter_phi_sigma = 0.01, dcenter_phi_offset = 0.;
  double dcenter_z_sigma = 3.6, dcenter_z_offset = 0.;

  double dcenter_z = (z1-z2-dcenter_z_offset)/dcenter_z_sigma;
  double dcenter_phi = (phi1-phi2-dcenter_phi_offset)/dcenter_phi_sigma;

  return sqrt(dcenter_phi*dcenter_phi+dcenter_z*dcenter_z);
}

void read_in_emcmap(){
  const char* directory_file = "/gpfs/mnt/gpfs02/phenix/plhf/plhf1/tongzhouguo/pi02gg/directory.txt";
  ifstream directory_stream(directory_file);
  string emcmap_path;
  getline(directory_stream, emcmap_path);
  directory_stream.close();

  ifstream readmap(emcmap_path.c_str());
  for (int i = 0; i < 8; ++i){
    for (int j = 0; j < 48; ++j){
      for (int k = 0; k < 96; ++k){
        EMCMAP[i][j][k] = 0;
      }
    }
  }
  int armsect = 0, ypos = 0, zpos = 0, status = 0;
  std::cout<<"reading EMCal dead map: "<<std::endl;
  while (readmap >> armsect >> ypos >> zpos >> status){
      EMCMAP[armsect][ypos][zpos] = status;
  }
  readmap.close();
}

bool apply_emcmap(int sect, int y, int z){
  if (y==0 || z==0) return false;
  if ( sect < 6 && ( y == 35 || z == 71) ) return false;
  if ( sect > 5 && ( y == 47 || z == 95) ) return false;
  if (EMCMAP[sect][y][z]) return false;
  return true;
}

bool single_cut(MyTrack* mytrk){
  int _side = mytrk->GetDCside();
  int _arm = mytrk->GetArm();
  float _phi = mytrk->GetPhiDC();
  float _alpha = mytrk->GetAlpha(); 
  float _zed = mytrk->GetZDC();

  float _board = -999;
  if(_arm == 0) _board = (3.72402-_phi+0.008047*cos(_phi+0.87851))/0.01963496;
  else if(_arm == 1) _board = (0.573231+_phi-0.0046*cos(_phi+0.05721))/0.01963496;
  if(_board < -99) return false;

  bool dead_area = DCdeadArea(_alpha, _phi, _board, _zed);
  if(dead_area) return false;

  double _p = sqrt(mytrk->GetPx()*mytrk->GetPx() + mytrk->GetPy()*mytrk->GetPy() + mytrk->GetPz()*mytrk->GetPz());
  double _theta = mytrk->GetThe0();

  double _pt = _p * sin(_theta);
  if (_pt<ELE_PT_MIN) return false;

  double _e = mytrk->GetEcore();
  if(_e/_p < ELE_EOP_MIN) return false;
  if(_e/_p > ELE_EOP_MAX) return false;

  double _n0 = mytrk->GetN0();
  if(_n0 < ELE_N0_MIN) return false;

  int _charge = mytrk->GetCharge();
  if(fabs(_charge) != 1) return false;

  double _emcdz = mytrk->GetEmcdz();
  if(fabs(_emcdz) > ELE_EMCDZ_MAX) return false;

  double _emcdphi = mytrk->GetEmcdphi();
  if(fabs(_emcdphi) > ELE_EMCDPHI_MAX) return false;

  return true;
}

float radius_r;
float phi_positron;
float phi_electron;
float theta_positron;  
float theta_electron;  
bool solution(MyTrack* mytrk1, MyTrack* mytrk2, MyPair* mypair, Reconstruction* reco, float zVtx){
  float DPHI=0.005, R_LO=RPAIR_LO, R_HI=RPAIR_HI;
  reco->findIntersection(mytrk1, mytrk2, mypair, zVtx);
  radius_r = mypair->GetRPair();
  phi_electron = mypair->GetPhiElectron();
  phi_positron = mypair->GetPhiPositron();
  theta_electron = mypair->GetThetaElectron();
  theta_positron = mypair->GetThetaPositron();
  if ( (radius_r<=R_LO) || (radius_r>=R_HI) ) return false;

  float dphi_r = mypair->GetPhiElectron()-mypair->GetPhiPositron();
  if ( dphi_r>TMath::Pi() )  dphi_r = 2*TMath::Pi()-dphi_r; // 1.3pi->0.7pi
  if ( dphi_r<-TMath::Pi() ) dphi_r = -2*TMath::Pi()-dphi_r; // -1.3pi->-0.7pi
  if ( TMath::Abs(dphi_r)>=DPHI ) return false;
  
  return true;
}

void get_Ntag_uncorr_cut4(const char* inFile = "/phenix/plhf/tongzhouguo/taxi/Run12CuAu200MinBias/19325/data/372403.root", const char* outFile = "test.root", const char* runno = "372403", const int system = 2, const int mode = 0)
{ // start make_TTree
  //system = 0 for pp; system = 1 for pAu
  //mode = 0 for data; mode = 1 for simulation; mode = 2 for embedding
  
  gSystem->Load("/direct/phenix+u/tongzhouguo/install/lib/libDileptonAnalysisEvent");
  gSystem->Load("/direct/phenix+u/tongzhouguo/install/lib/libDileptonAnalysisReco");
  Reconstruction reco("/gpfs/mnt/gpfs02/phenix/plhf/plhf1/tongzhouguo/yuri_embed/embed/analysis/emb/lookup_3D_one_phi.root");

  read_in_emcmap();

  TString inFile_A = inFile;
  TString inFile_B = inFile;

  TFile* input_A = new TFile(inFile_A,"READ");
  if(!(input_A)){
    cout << "no input_A file" << endl;
    exit(1);
  }
  TFile* input_B = new TFile(inFile_B,"READ");
  if(!(input_B)){
    cout << "no input_B file" << endl;
    exit(1);
  }
  
  TTree* T_A = (TTree*)input_A->Get("T");
  TBranch* br_A = T_A->GetBranch("MyEvent");
  MyEvent* event_A = 0;
  br_A->SetAddress(&event_A);
  TTree* T_B = (TTree*)input_B->Get("T");
  TBranch* br_B = T_B->GetBranch("MyEvent");
  MyEvent* event_B = 0;
  br_B->SetAddress(&event_B);
  cout << "Trees read!" << endl; 
  TFile* output = new TFile(outFile,"RECREATE");

  //define histograms
  h_nevents = new TH1F("h_nevents","Event counter", 11, -0.5, 10.5);
  for(int icent = 0; icent < centbin; icent++){
    fg2d_eemass_reco_dzed[icent] = new TH2F(Form("fg2d_eemass_reco_dzed_icent%d",icent), "eemass fg", 200, 0.0, 1.0, 300, 0.0, 15.0);

    bg2d_eemass_reco_dzed[icent] = new TH2F(Form("bg2d_eemass_reco_dzed_icent%d",icent), "eemass bg", 200, 0.0, 1.0, 300, 0.0, 15.0);

    fg2d_eegmass_reco_dzed[icent] = new TH2F(Form("fg2d_eegmass_reco_dzed_icent%d",icent), "eegmass pi0 fg", 200, 0.0, 1.0, 300, 0.0, 15.0);

    bg2d_eegmass_reco_dzed[icent] = new TH2F(Form("bg2d_eegmass_reco_dzed_icent%d",icent), "eegmass pi0 bg", 200, 0.0, 1.0, 300, 0.0, 15.0);
  }

  //TLorentzVector p_A1, p_A2, emcPhoton_A, emcPhoton_B;
  //TLorentzVector convPhoton_AA, pi0_AA, pi0_AB;
  int nevt = T_A->GetEntries();
  float w_pt = 1;

  //==============================
  //         Event A Loop
  //==============================
  for (int ievent_A = 0; ievent_A < nevt; ievent_A++){ // start Event A loop
    if (ievent_A%1000000==0) cout << "Event: " << ievent_A << " / " << nevt << endl;
  //for (int ievent_A = 0; ievent_A < 5000; ievent_A++){
    //if (ievent_A%100==0) cout << "Event: " << ievent_A << " / " << nevt << endl;

    h_nevents->Fill(0);
    event_A->ClearEvent();
    br_A->GetEntry(ievent_A);
    h_nevents->Fill(1);
  
    int ntrack_A = event_A->GetNtrack();
    int nclust_A = event_A->GetNcluster();
    double zVtx_A = event_A->GetVtxZ();
    float cent_A = event_A->GetCentrality();
    float bbcq_A = event_A->GetBBCcharge();

    if ( cent_A<0 || cent_A>93 ) continue;
    if ( ntrack_A == 0 ) continue; h_nevents->Fill(2);
    if ( TMath::Abs(zVtx_A)>bbcz_cut_val ) continue; h_nevents->Fill(3);
    if ( bbcq_A>bbcq_cut_val ) continue; h_nevents->Fill(4);

    int icent = -999;
    if(cent_A > 0 && cent_A <= 20) icent = 0;
    else if(cent_A > 20 && cent_A <= 40) icent = 1;
    else if(cent_A > 40 && cent_A <= 60) icent = 2;
    else if(cent_A > 60 && cent_A <= 93) icent = 3;

    //===========================================
    //       Track Selection for Event A
    //===========================================
    int ghost_A[40], real_A[40];
    int all_A[40];
    int nghost_A = 0, nreal_A = 0, nall_A = 0;

    for (int k1 = 0; k1 < ntrack_A; ++k1){
      if ( !single_cut(&(event_A->GetEntry(k1)))) continue; // eid cuts
      all_A[nall_A] = k1;
      ++nall_A;        
      int ghost_flag = 0;

      for (int k2 = 0; k2 < ntrack_A; ++k2){ // make sure k2 start from 0
        if ( k1==k2 ) continue;
        if ( !single_cut(&(event_A->GetEntry(k2))) ) continue;
        // found a RICH ghost pair
        if ( getDcenter((event_A->GetEntry(k1)).GetCrkphi(), (event_A->GetEntry(k1)).GetCrkz(), (event_A->GetEntry(k2)).GetCrkphi(), (event_A->GetEntry(k2)).GetCrkz()) < DCENTERCUT ) { ghost_flag = 1; break; }
      }
      if ( ghost_flag ) { ghost_A[nghost_A] = k1; ++nghost_A; }
      else { real_A[nreal_A] = k1; ++nreal_A; }
    }
    
    if(nreal_A == 0) continue; h_nevents->Fill(5);

    if (mode == 0 && ievent_A <= 100000){
      int poold_ee = 0;
      for (int ievent_B = ievent_A+10; ievent_B < ievent_A + 10000 && ievent_B < nevt; ievent_B++){
        if(poold_ee>=POOLD_EE) break;
        event_B->ClearEvent();
        br_B->GetEntry(ievent_B);

        int ntrack_B = event_B->GetNtrack();
        double zVtx_B = event_B->GetVtxZ();
        float cent_B = event_B->GetCentrality();
        float bbcq_B = event_B->GetBBCcharge();

        if ( ntrack_B == 0 ) continue;
        if ( cent_B<0 || cent_B>93 ) continue;
        if ( bbcq_B>bbcq_cut_val ) continue;
        if ( TMath::Abs(zVtx_B)>bbcz_cut_val ) continue;
        if(fabs(cent_A - cent_B) > 5.0) continue;
        if(fabs(zVtx_A - zVtx_B) > 2.5) continue;

        int real_B[1000];
        int nreal_B = 0;
        for (int kB = 0; kB < ntrack_B; ++kB){
          if ( !single_cut(&(event_B->GetEntry(kB))) ) continue;
          if (nreal_B < 1000){
            real_B[nreal_B] = kB;
            ++nreal_B;
          }
        }
        if(nreal_B == 0) continue;
        ++poold_ee;

        for (int ireal_A = 0; ireal_A < nreal_A; ++ireal_A){
          MyTrack mytrk_A = event_A->GetEntry(real_A[ireal_A]);
          int charge_A = mytrk_A.GetCharge();
          int arm_A = mytrk_A.GetArm();
          float zed_A = mytrk_A.GetZDC();

          TLorentzVector p_A_DC;
          p_A_DC.Clear();
          p_A_DC.SetPx(mytrk_A.GetPx());
          p_A_DC.SetPy(mytrk_A.GetPy());
          p_A_DC.SetPz(mytrk_A.GetPz());
          p_A_DC.SetE(sqrt(pow(p_A_DC.P(),2) + Me2));

          for (int ireal_B = 0; ireal_B < nreal_B; ++ireal_B){
            MyTrack mytrk_B = event_B->GetEntry(real_B[ireal_B]);
            int charge_B = mytrk_B.GetCharge();
            int arm_B = mytrk_B.GetArm();
            float zed_B = mytrk_B.GetZDC();

            if (charge_A == charge_B) continue;
            if (arm_A != arm_B) continue;

            TLorentzVector p_B_DC;
            p_B_DC.Clear();
            p_B_DC.SetPx(mytrk_B.GetPx());
            p_B_DC.SetPy(mytrk_B.GetPy());
            p_B_DC.SetPz(mytrk_B.GetPz());
            p_B_DC.SetE(sqrt(pow(p_B_DC.P(),2) + Me2));

            TLorentzVector convPhoton_AB;
            convPhoton_AB.Clear();
            convPhoton_AB = p_A_DC + p_B_DC;
            if(fabs(zed_A-zed_B) < DZED_CUT){
              bg2d_eemass_reco_dzed[icent]->Fill(convPhoton_AB.M(), convPhoton_AB.Pt(), w_pt);
            }
          }
        }
      }
    }

    //======================================
    //      Electron/Positron A1 Loop
    //======================================
    for (int ireal_A1 = 0; ireal_A1 < nreal_A; ireal_A1++){ // Start E/P A1 Loop
      MyTrack mytrk_A1 = event_A->GetEntry(real_A[ireal_A1]);

      float momx_A1 = mytrk_A1.GetPx();
      float momy_A1 = mytrk_A1.GetPy();
      float momz_A1 = mytrk_A1.GetPz();

      float phi_A1 = mytrk_A1.GetPhi0();
      int arm_A1 = mytrk_A1.GetArm();
      int charge_A1 = mytrk_A1.GetCharge();
      int emcid_A1 = mytrk_A1.GetEmcId();
      float zed_A1 = mytrk_A1.GetZDC();

      //===================================
      //     Electron/Positron A2 Loop
      //===================================
      for (int ireal_A2 = ireal_A1+1; ireal_A2 < nreal_A; ireal_A2++){ // Start E/P A2 Loop
        MyTrack mytrk_A2 = event_A->GetEntry(real_A[ireal_A2]);

        float momx_A2 = mytrk_A2.GetPx();
        float momy_A2 = mytrk_A2.GetPy();
        float momz_A2 = mytrk_A2.GetPz();

        float phi_A2 = mytrk_A2.GetPhi0();
        int arm_A2 = mytrk_A2.GetArm();
        int charge_A2 = mytrk_A2.GetCharge();
        int emcid_A2 = mytrk_A2.GetEmcId();	
        float zed_A2 = mytrk_A2.GetZDC();

        float dzed = fabs(zed_A1-zed_A2);   
        if (fabs(phi_A1-phi_A2)<PC1_DPHI_CUT && fabs(zed_A1-zed_A2)<PC1_DZ_CUT) continue;
        if (charge_A1 == charge_A2) continue;
        if (arm_A1 != arm_A2) continue; 

        MyPair mypair_AA;
        if (!solution(&mytrk_A1, &mytrk_A2, &mypair_AA, &reco, zVtx_A)) continue;
        TVector3 vec_A1;
        TVector3 vec_A2;
        if(charge_A1==1){
          vec_A1 = reco.findMomentum(&mytrk_A1, radius_r, phi_positron, theta_positron, zVtx_A);
          vec_A2 = reco.findMomentum(&mytrk_A2, radius_r, phi_electron, theta_electron, zVtx_A);
        }
        if(charge_A1==-1){
          vec_A2 = reco.findMomentum(&mytrk_A2, radius_r, phi_positron, theta_positron, zVtx_A);
          vec_A1 = reco.findMomentum(&mytrk_A1, radius_r, phi_electron, theta_electron, zVtx_A);
        }
        
        TLorentzVector p_A1;
        p_A1.Clear();
        p_A1.SetPx(vec_A1.Px());
        p_A1.SetPy(vec_A1.Py());
        p_A1.SetPz(vec_A1.Pz());
        p_A1.SetE(sqrt(pow(p_A1.P(),2) + Me2));

        TLorentzVector p_A2;
        p_A2.Clear();
        p_A2.SetPx(vec_A2.Px());
        p_A2.SetPy(vec_A2.Py());
        p_A2.SetPz(vec_A2.Pz());
        p_A2.SetE(sqrt(pow(p_A2.P(),2) + Me2));

        TLorentzVector p_A1_DC;
        p_A1_DC.Clear();
        p_A1_DC.SetPx(momx_A1);
        p_A1_DC.SetPy(momy_A1);
        p_A1_DC.SetPz(momz_A1);
        p_A1_DC.SetE(sqrt(pow(p_A1_DC.P(),2) + Me2));

        TLorentzVector p_A2_DC;
        p_A2_DC.Clear();
        p_A2_DC.SetPx(momx_A2);
        p_A2_DC.SetPy(momy_A2);
        p_A2_DC.SetPz(momz_A2);
        p_A2_DC.SetE(sqrt(pow(p_A2_DC.P(),2) + Me2));
        
        TLorentzVector convPhoton_AA;
        convPhoton_AA.Clear();
        convPhoton_AA = p_A1_DC + p_A2_DC;
        float Pt_AA = convPhoton_AA.Pt();
        if(dzed < DZED_CUT){
          fg2d_eemass_reco_dzed[icent]->Fill(convPhoton_AA.M(), convPhoton_AA.Pt(), w_pt);
        }

        if((convPhoton_AA.M()<0.01)||(convPhoton_AA.M()>0.15)) continue;
        // combine with photons from same event 
        for (int iclust_A = 0; iclust_A < nclust_A; ++iclust_A){
          MyCluster myclust_A = event_A->GetClusterEntry(iclust_A);
          float xclust_A = myclust_A.GetX();
          float yclust_A = myclust_A.GetY();
          float zclust_A = myclust_A.GetZ()-zVtx_A; // subtract the zvertex
          float e_A = myclust_A.GetE() * PHOTON_ESCALE;
          float chi2_A   = myclust_A.GetChi2();

          //====================================================================
          //                    apply cluster cuts
          //====================================================================
          if(!apply_emcmap(7-myclust_A.GetSect(),myclust_A.GetIY(),myclust_A.GetIZ())) continue;
          if(e_A < ecore_cut) continue;
          if(chi2_A > chi2_cut) continue;
          if(myclust_A.GetID() == emcid_A1 || myclust_A.GetID() == emcid_A2) continue;

          TLorentzVector emcPhoton_A;
          emcPhoton_A.Clear();
          emcPhoton_A.SetPx( e_A*xclust_A/sqrt(xclust_A*xclust_A+yclust_A*yclust_A+zclust_A*zclust_A) );
          emcPhoton_A.SetPy( e_A*yclust_A/sqrt(xclust_A*xclust_A+yclust_A*yclust_A+zclust_A*zclust_A) );
          emcPhoton_A.SetPz( e_A*zclust_A/sqrt(xclust_A*xclust_A+yclust_A*yclust_A+zclust_A*zclust_A) );
          emcPhoton_A.SetE( e_A );

          TLorentzVector pi0_AA;
          pi0_AA.Clear();
          pi0_AA = p_A1 + p_A2  + emcPhoton_A;
          float Mass_AA = pi0_AA.M();
          if(dzed < DZED_CUT){fg2d_eegmass_reco_dzed[icent]->Fill(Mass_AA, Pt_AA, w_pt);}

        } // End Photon loop Event A

        // combine with photons from different event
        if (mode > 0) continue;
        if(ievent_A > 100000) continue;
        int poold = 0;

        //====================================
        //       Event B Loop
        //====================================
        for (int ievent_B = ievent_A+10; ievent_B < ievent_A + 10000 && ievent_B < nevt; ievent_B++){ // Start Event B Loop
          if(poold>=POOLD) break;
          event_B->ClearEvent();
          br_B->GetEntry(ievent_B);
	
          int ntrack_B = event_B->GetNtrack();
          int nclust_B = event_B->GetNcluster();
          double zVtx_B = event_B->GetVtxZ();
          float cent_B = event_B->GetCentrality();
          float bbcq_B = event_B->GetBBCcharge();

          if ( nclust_B==0 ) continue;
          if ( cent_B<0 || cent_B>93 ) continue;
          if ( bbcq_B>bbcq_cut_val ) continue;
          if ( TMath::Abs(zVtx_B)>bbcz_cut_val ) continue;
          if(fabs(cent_A - cent_B) > 5.0) continue;
          if(fabs(zVtx_A - zVtx_B) > 2.5) continue;
          poold++;

          for (int iclust_B = 0; iclust_B < nclust_B; ++iclust_B){
            MyCluster myclust_B = event_B->GetClusterEntry(iclust_B);
            float xclust_B = myclust_B.GetX();
            float yclust_B = myclust_B.GetY();
            float zclust_B = myclust_B.GetZ()-zVtx_B; // subtract the zvertex
            float e_B  = myclust_B.GetEcore() * PHOTON_ESCALE;
            float chi2_B   = myclust_B.GetChi2();
            
            //====================================================================
            //                    apply cluster cuts
            //====================================================================
            if(!apply_emcmap(7-myclust_B.GetSect(),myclust_B.GetIY(),myclust_B.GetIZ())) continue;
            if(e_B < ecore_cut) continue;
            if(chi2_B > chi2_cut) continue;

            TLorentzVector emcPhoton_B;
            emcPhoton_B.Clear();
            emcPhoton_B.SetPx( e_B*xclust_B/sqrt(xclust_B*xclust_B+yclust_B*yclust_B+zclust_B*zclust_B) );
            emcPhoton_B.SetPy( e_B*yclust_B/sqrt(xclust_B*xclust_B+yclust_B*yclust_B+zclust_B*zclust_B) );
            emcPhoton_B.SetPz( e_B*zclust_B/sqrt(xclust_B*xclust_B+yclust_B*yclust_B+zclust_B*zclust_B) );
            emcPhoton_B.SetE( e_B );

            TLorentzVector pi0_AB;
            pi0_AB.Clear();
            pi0_AB = p_A1 + p_A2 + emcPhoton_B;
            float Mass_AB = pi0_AB.M();
            if(dzed < DZED_CUT){ 
              bg2d_eegmass_reco_dzed[icent]->Fill(Mass_AB, Pt_AA, w_pt);   
            }
          } // End Photon loop Event B
        } //End Event_B Loop
      } // End Track E/P 2 Loop
    } // End E/P A1 Loop
  } // End Event A loop

  output->cd();
  h_nevents->Write();
  for(int icent = 0; icent < centbin; icent++){
    fg2d_eemass_reco_dzed[icent]->Write();
    bg2d_eemass_reco_dzed[icent]->Write();
    fg2d_eegmass_reco_dzed[icent]->Write();
    bg2d_eegmass_reco_dzed[icent]->Write();
  }
  input_A->Close();
  input_B->Close();
  output->Close();
} // End make_TTree
