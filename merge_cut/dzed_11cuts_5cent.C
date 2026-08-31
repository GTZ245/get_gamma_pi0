#include <iostream>
#include <cmath>
#include <TFile.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TGaxis.h>
#include <TROOT.h>
#include <TSystem.h>
#include <TMath.h>
#include <TFitResultPtr.h>
#include <fstream>
#include <cstdlib>
#include <vector>

using namespace std;

const int input_centbin = 4;
const int centbin = 5;
const int cutbin = 13;
const double cent_lo[centbin] = {0, 20, 40, 60, 0};
const double cent_hi[centbin] = {20, 40, 60, 93, 93};
float nevents = 1.0;

const int max_ptbin = 100;
const char* ptbin_filename = "/gpfs/mnt/gpfs02/phenix/plhf/plhf1/tongzhouguo/draw_Rgamma/ptbin.txt";
int ptbin = 0;
double pt_lo[max_ptbin] = {0};
double pt_hi[max_ptbin] = {0};
double pt_mid[max_ptbin] = {0};
double pt_diff[max_ptbin] = {0};

void read_ptbin(){
  std::ifstream fin_ptbin(ptbin_filename);
  if(!fin_ptbin){
    std::cout << "Cannot open " << ptbin_filename << std::endl;
    exit(1);
  }

  fin_ptbin >> ptbin;
  if(ptbin <= 0 || ptbin > max_ptbin){
    std::cout << "Bad ptbin number in " << ptbin_filename << std::endl;
    exit(1);
  }

  for(int ipt = 0; ipt < ptbin; ++ipt){
    fin_ptbin >> pt_lo[ipt] >> pt_hi[ipt];
    if(!fin_ptbin || pt_hi[ipt] <= pt_lo[ipt]){
      std::cout << "Bad ptbin line " << ipt + 1 << " in " << ptbin_filename << std::endl;
      exit(1);
    }
    pt_mid[ipt] = 0.5 * (pt_lo[ipt] + pt_hi[ipt]);
    pt_diff[ipt] = pt_hi[ipt] - pt_lo[ipt];
  }

  fin_ptbin.close();
}

// User-selectable pi0 mixed-event normalization windows.  The option is
// exposed by the entry function; keep the four choices here in one place.
const int NORM_WINDOW_COUNT = 4;
const double NORM_PI0_LO[NORM_WINDOW_COUNT] = {0.20, 0.20, 0.22, 0.25};
const double NORM_PI0_HI[NORM_WINDOW_COUNT] = {0.35, 0.40, 0.43, 0.43};
const double RESIDUAL_FIT_LO = 0.09;
const double RESIDUAL_FIT_HI = 0.40;
const double MASS_LO = 0.01, MASS_HI = 0.15;
const double MASS_PI0_LO_new = 0.09, MASS_PI0_HI_new = 0.18;

double get_mass_pi0_lo(int icut){
  //if(icut == 11) return 0.105;
  //if(icut == 12) return 0.07;
  return MASS_PI0_LO_new;
}

double get_mass_pi0_hi(int icut){
  //if(icut == 11) return 0.155;
  //if(icut == 12) return 0.2;
  return MASS_PI0_HI_new;
}
const double peak_lo1 = 0.0, peak_hi1 = 0.06, peak_lo2 = 0.09, peak_hi2 = 0.18;

TH2F* fg2d_eemass[centbin] = {0};
TH2F* bg2d_eemass[centbin] = {0};
TH1F* fg1d_eemass[centbin][max_ptbin] = {{0}};
TH1F* bg1d_eemass[centbin][max_ptbin] = {{0}};
TH1F* bg1d_norm_eemass[centbin][max_ptbin] = {{0}};
TH1F* sg1d_eemass[centbin][max_ptbin] = {{0}};

TGraphErrors* yield_ee[centbin] = {0};
TGraphErrors* yield_eeg[centbin] = {0};

double nincl_ee[centbin][max_ptbin] = {{0}};
double nincl_err_ee[centbin][max_ptbin] = {{0}};
double nincl_eeg[centbin][max_ptbin] = {{0}};
double nincl_err_eeg[centbin][max_ptbin] = {{0}};
double ratio_val[centbin][max_ptbin] = {{0}};
double ratio_err[centbin][max_ptbin] = {{0}};

TH2F* h2d_frg[centbin] = {0};
TH2F* h2d_bkg[centbin] = {0};

TH1F* h1d_frg[centbin][max_ptbin] = {{0}};
TH1F* h1d_bkg[centbin][max_ptbin] = {{0}};
TH1F* h1d_frg_original[centbin][max_ptbin] = {{0}};
TH1F* h1d_bkg_original[centbin][max_ptbin] = {{0}};
TH1F* h1d_signal[centbin][max_ptbin] = {{0}};
TH1F* h1d_fit_ratio[centbin][max_ptbin] = {{0}};
TH1F* h1d_signal_pi0[centbin][max_ptbin] = {{0}};

double nincl_pi0[centbin][max_ptbin] = {{0}};
double nincl_pi0_err[centbin][max_ptbin] = {{0}};

TH1F* frg_bkg_ratio[centbin][max_ptbin] = {{0}};
TH1F* h1d_raw_pi0[centbin] = {0};
TH1F* h1d_mean_pi0[centbin] = {0};
TH1F* h1d_sigma_pi0[centbin] = {0};

static bool reject;

void reset_arrays(){
  for(int icent = 0; icent < centbin; icent++){
    fg2d_eemass[icent] = 0;
    bg2d_eemass[icent] = 0;
    h2d_frg[icent] = 0;
    h2d_bkg[icent] = 0;
    yield_ee[icent] = 0;
    yield_eeg[icent] = 0;
    h1d_raw_pi0[icent] = 0;
    h1d_mean_pi0[icent] = 0;
    h1d_sigma_pi0[icent] = 0;
    for(int ipt = 0; ipt < ptbin; ipt++){
      fg1d_eemass[icent][ipt] = 0;
      bg1d_eemass[icent][ipt] = 0;
      bg1d_norm_eemass[icent][ipt] = 0;
      sg1d_eemass[icent][ipt] = 0;
      h1d_frg[icent][ipt] = 0;
      h1d_bkg[icent][ipt] = 0;
      h1d_frg_original[icent][ipt] = 0;
      h1d_bkg_original[icent][ipt] = 0;
      h1d_signal[icent][ipt] = 0;
      h1d_fit_ratio[icent][ipt] = 0;
      h1d_signal_pi0[icent][ipt] = 0;
      frg_bkg_ratio[icent][ipt] = 0;
      nincl_ee[icent][ipt] = 0;
      nincl_err_ee[icent][ipt] = 0;
      nincl_eeg[icent][ipt] = 0;
      nincl_err_eeg[icent][ipt] = 0;
      nincl_pi0[icent][ipt] = 0;
      nincl_pi0_err[icent][ipt] = 0;
      ratio_val[icent][ipt] = 0;
      ratio_err[icent][ipt] = 0;
    }
  }
}

double fline0_pi0(double* x, double* par){
  if(reject && ((x[0] >= peak_lo1 && x[0] < peak_hi1) || (x[0] >= peak_lo2 && x[0] < peak_hi2))){
    TF1::RejectPoint();
    return 0;
  }
  return par[0];
}

double fline1_pi0(double* x, double* par){
  if(reject && ((x[0] >= peak_lo1 && x[0] < peak_hi1) || (x[0] >= peak_lo2 && x[0] < peak_hi2))){
    TF1::RejectPoint();
    return 0;
  }
  return par[0] + par[1] * x[0];
}

double fline2_pi0(double* x, double* par){
  if(reject && ((x[0] >= peak_lo1 && x[0] < peak_hi1) || (x[0] >= peak_lo2 && x[0] < peak_hi2))){
    TF1::RejectPoint();
    return 0;
  }
  return par[0] + par[1] * x[0] + par[2] * x[0] * x[0];
}

double fline3_pi0(double* x, double* par){
  if(reject && (x[0] >= peak_lo2 && x[0] < peak_hi2)){
    TF1::RejectPoint();
    return 0;
  }
  return par[0] + par[1] * x[0] + par[2] * x[0] * x[0] + par[3] * x[0] * x[0] * x[0];
}

double fline4_pi0(double* x, double* par){
  if(reject && ((x[0] >= peak_lo1 && x[0] < peak_hi1) || (x[0] >= peak_lo2 && x[0] < peak_hi2))){
    TF1::RejectPoint();
    return 0;
  }
  return par[0] + par[1] * x[0] + par[2] * x[0] * x[0] + par[3] * x[0] * x[0] * x[0] + par[4] * x[0] * x[0] * x[0] * x[0];
}

TH2F* get_h2(TFile* fin, const char* hname){
  TH2F* h = (TH2F*)fin->Get(hname);
  if(!h){
    cout << "Missing histogram: " << hname << endl;
    exit(1);
  }
  h->SetDirectory(0);
  return h;
}

void read_hist(TFile* fin, int icut, const char* cut_name){
  for(int icent = 0; icent < input_centbin; ++icent){
    fg2d_eemass[icent] = get_h2(fin, Form("fg2d_eemass_reco_%s_icent%d_icut%d", cut_name, icent, icut));
  }

  fg2d_eemass[4] = (TH2F*)fg2d_eemass[0]->Clone(Form("fg2d_eemass_reco_%s_icent4_icut%d", cut_name, icut));
  fg2d_eemass[4]->SetDirectory(0);
  for(int icent = 1; icent < input_centbin; ++icent){
    fg2d_eemass[4]->Add(fg2d_eemass[icent]);
  }
}

void read_pi0_hist(TFile* fin, int icut, int icent, const char* cut_name){
  if(icent < input_centbin){
    h2d_frg[icent] = get_h2(fin, Form("fg2d_eegmass_reco_%s_icent%d_icut%d", cut_name, icent, icut));
    h2d_bkg[icent] = get_h2(fin, Form("bg2d_eegmass_reco_%s_icent%d_icut%d", cut_name, icent, icut));
  }
  else{
    TH2F* h2d_frg_tmp[input_centbin] = {0};
    TH2F* h2d_bkg_tmp[input_centbin] = {0};
    for(int jcent = 0; jcent < input_centbin; ++jcent){
      h2d_frg_tmp[jcent] = get_h2(fin, Form("fg2d_eegmass_reco_%s_icent%d_icut%d", cut_name, jcent, icut));
      h2d_bkg_tmp[jcent] = get_h2(fin, Form("bg2d_eegmass_reco_%s_icent%d_icut%d", cut_name, jcent, icut));
    }

    h2d_frg[icent] = (TH2F*)h2d_frg_tmp[0]->Clone(Form("fg2d_eegmass_reco_%s_icent%d_icut%d", cut_name, icent, icut));
    h2d_bkg[icent] = (TH2F*)h2d_bkg_tmp[0]->Clone(Form("bg2d_eegmass_reco_%s_icent%d_icut%d", cut_name, icent, icut));
    h2d_frg[icent]->SetDirectory(0);
    h2d_bkg[icent]->SetDirectory(0);
    for(int jcent = 1; jcent < input_centbin; ++jcent){
      h2d_frg[icent]->Add(h2d_frg_tmp[jcent]);
      h2d_bkg[icent]->Add(h2d_bkg_tmp[jcent]);
    }
  }
}

void slice_pt(int icut){
  for(int icent = 0; icent < centbin; ++icent){
    for(int ipt = 0; ipt < ptbin; ++ipt){
      fg2d_eemass[icent]->GetYaxis()->SetRangeUser(pt_lo[ipt], pt_hi[ipt]);
      fg1d_eemass[icent][ipt] = (TH1F*)fg2d_eemass[icent]->ProjectionX(Form("fg1d_eemass_cent%d_pt%d_icut%d", icent, ipt, icut));
      fg1d_eemass[icent][ipt]->SetName(Form("fg1d_eemass_cent%d_pt%d_icut%d", icent, ipt, icut));
      fg1d_eemass[icent][ipt]->Sumw2();
    }
  }
}

void scale_bg(int icut, const char* cut_name){
  for(int icent = 0; icent < centbin; ++icent){
    for(int ipt = 0; ipt < ptbin; ++ipt){
      sg1d_eemass[icent][ipt] = (TH1F*)fg1d_eemass[icent][ipt]->Clone(Form("sg1d_eemass_cent%d_pt%d_icut%d", icent, ipt, icut));

      double bin_width_sg = sg1d_eemass[icent][ipt]->GetBinWidth(1);
      int mass_lo_bin = sg1d_eemass[icent][ipt]->FindBin(MASS_LO + 0.01 * bin_width_sg);
      int mass_hi_bin = sg1d_eemass[icent][ipt]->FindBin(MASS_HI - 0.01 * bin_width_sg);
      for(int ibin = mass_lo_bin; ibin < mass_hi_bin + 1; ++ibin){
        nincl_ee[icent][ipt] += sg1d_eemass[icent][ipt]->GetBinContent(ibin);
        nincl_err_ee[icent][ipt] += pow(sg1d_eemass[icent][ipt]->GetBinError(ibin), 2.0);
      }
      nincl_err_ee[icent][ipt] = sqrt(nincl_err_ee[icent][ipt]) / (pt_diff[ipt] * nevents);
      nincl_ee[icent][ipt] = nincl_ee[icent][ipt] / (pt_diff[ipt] * nevents);
    }

    yield_ee[icent] = new TGraphErrors(ptbin);
    yield_ee[icent]->SetName(Form("yield_ee_cent%d_icut%d", icent, icut));
    for(int ipt = 0; ipt < ptbin; ++ipt){
      yield_ee[icent]->SetPoint(ipt, pt_mid[ipt], nincl_ee[icent][ipt]);
      yield_ee[icent]->SetPointError(ipt, 0, nincl_err_ee[icent][ipt]);
    }

    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    TCanvas* ccc = new TCanvas(Form("c_yield_ee_cent%d_icut%d", icent, icut), "", 800, 800);
    TH1F* h = new TH1F(Form("h_yield_ee_cent%d_icut%d", icent, icut), "", 28, 0, 7);
    ccc->cd();
    gPad->SetLeftMargin(0.12);
    gPad->SetRightMargin(0.035);
    gPad->SetBottomMargin(0.10);
    gPad->SetTopMargin(0.035);
    gPad->SetTicks(1, 1);
    gPad->SetGrid(0, 0);
    gPad->SetLogy();
    h->SetMinimum(1e1);
    h->SetMaximum(1e8);
    h->GetYaxis()->SetTitle("dN_{ee}/dp_{T}");
    h->GetYaxis()->SetTitleOffset(1.5);
    h->GetXaxis()->SetTitle("p_{T} [GeV]");
    h->Draw();
    yield_ee[icent]->SetMarkerColor(icent + 1);
    yield_ee[icent]->SetLineColor(icent + 1);
    yield_ee[icent]->SetMarkerStyle(20);
    yield_ee[icent]->SetMarkerSize(1.5);
    yield_ee[icent]->Draw("PSAME");
    ccc->Print(Form("./ee_%s/yield_cent%d_icut%d.pdf", cut_name, icent, icut));
    delete h;
    delete ccc;
  }
}

void draw_plots(int icut, const char* cut_name){
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  TGaxis::SetMaxDigits(3);

  for(int icent = 0; icent < centbin; ++icent){
    for(int ipt = 0; ipt < ptbin; ++ipt){
      TCanvas* cc = new TCanvas(Form("cc_ee_fg_cent%d_pt%d_icut%d", icent, ipt, icut), "", 800, 800);
      cc->cd();
      gPad->SetLeftMargin(0.10);
      gPad->SetRightMargin(0.035);
      gPad->SetBottomMargin(0.10);
      gPad->SetTopMargin(0.045);
      gPad->SetTicks(1, 1);
      gPad->SetGrid(0, 0);
      float max = fg1d_eemass[icent][ipt]->GetMaximum();
      TH2F htemp_top("htemp_top", "", 74, 0, 0.37, 10, 0, 1.3 * max);
      htemp_top.Draw();
      htemp_top.GetXaxis()->SetTitle("m_{ee} [GeV]");
      fg1d_eemass[icent][ipt]->SetMarkerColor(kBlue);
      fg1d_eemass[icent][ipt]->SetLineColor(kBlue);
      fg1d_eemass[icent][ipt]->SetMarkerSize(0.3);
      fg1d_eemass[icent][ipt]->Draw("same");
      TLegend leg_top(0.53, 0.55, 0.79, 0.65);
      leg_top.SetBorderSize(0);
      leg_top.SetTextSize(0.035);
      leg_top.SetFillStyle(0);
      leg_top.AddEntry(fg1d_eemass[icent][ipt], "frg pairs", "l");
      leg_top.Draw("same");
      TLatex* tl_top = new TLatex();
      tl_top->SetTextAlign(11);
      tl_top->SetTextSize(0.03);
      tl_top->DrawLatexNDC(0.4, 0.88, Form("Run12 Cu+Au @ 200GeV, %.0f - %.0f%%", cent_lo[icent], cent_hi[icent]));
      tl_top->DrawLatexNDC(0.4, 0.84, Form("%.1f < p^{ee}_{T} < %.1fGeV      %s cut, icut%d", pt_lo[ipt], pt_hi[ipt], cut_name, icut));
      tl_top->DrawLatexNDC(0.4, 0.80, "FG ee pairs from photon conversions");
      cc->Print(Form("./ee_%s/fg_photon_eemass%d_%d_icut%d.pdf", cut_name, icent, ipt, icut));
      delete tl_top;
      delete cc;
    }
  }
}

void draw_subtracted(int icut, const char* cut_name){
  for(int icent = 0; icent < centbin; ++icent){
    for(int ipt = 0; ipt < ptbin; ++ipt){
      TCanvas* cc = new TCanvas(Form("cc_ee_sg_cent%d_pt%d_icut%d", icent, ipt, icut), "", 800, 800);
      cc->cd();
      gPad->SetLeftMargin(0.10);
      gPad->SetRightMargin(0.035);
      gPad->SetBottomMargin(0.10);
      gPad->SetTopMargin(0.045);
      gPad->SetTicks(1, 1);
      gPad->SetGrid(0, 0);
      float max = sg1d_eemass[icent][ipt]->GetMaximum();
      TH2F htemp_top("htemp_top", "", 56, 0, 0.28, 10, 0, 1.3 * max);
      htemp_top.Draw();
      htemp_top.GetXaxis()->SetTitle("m_{ee} [GeV]");
      sg1d_eemass[icent][ipt]->SetMarkerColor(kBlue);
      sg1d_eemass[icent][ipt]->SetLineColor(kBlue);
      sg1d_eemass[icent][ipt]->SetMarkerSize(0.3);
      sg1d_eemass[icent][ipt]->Draw("same");
      TLegend leg_top(0.53, 0.55, 0.79, 0.65);
      leg_top.SetBorderSize(0);
      leg_top.SetTextSize(0.035);
      leg_top.SetFillStyle(0);
      leg_top.AddEntry(sg1d_eemass[icent][ipt], "ee pairs", "l");
      leg_top.Draw("same");
      TLatex* tl_top = new TLatex();
      tl_top->SetTextAlign(11);
      tl_top->SetTextSize(0.03);
      tl_top->DrawLatexNDC(0.4, 0.88, Form("Run12 Cu+Au @ 200GeV, %.0f - %.0f%%", cent_lo[icent], cent_hi[icent]));
      tl_top->DrawLatexNDC(0.4, 0.84, Form("%.1f < p^{ee}_{T} < %.1fGeV      %s cut, icut%d", pt_lo[ipt], pt_hi[ipt], cut_name, icut));
      tl_top->DrawLatexNDC(0.4, 0.80, "FG ee pairs from photon conversions");
      cc->Print(Form("./ee_%s/fg_photon_eemass_integral%d_%d_icut%d.pdf", cut_name, icent, ipt, icut));
      delete tl_top;
      delete cc;
    }
  }
}

void slice_pt_pi0(int icent, int icut){
  cout << "Slicing into pt-bins, icut = " << icut << ", icent = " << icent << endl;
  for(int ipt = 0; ipt < ptbin; ++ipt){
    h2d_frg[icent]->GetYaxis()->SetRangeUser(pt_lo[ipt], pt_hi[ipt]);
    h1d_frg[icent][ipt] = (TH1F*)h2d_frg[icent]->ProjectionX(Form("h1d_frg_cent%d_pt%d_icut%d", icent, ipt, icut));
    h1d_frg[icent][ipt]->SetName(Form("h1d_frg_cent%d_pt%d_icut%d", icent, ipt, icut));
    h1d_frg_original[icent][ipt] = (TH1F*)h2d_frg[icent]->ProjectionX(Form("h1d_frg_original_cent%d_pt%d_icut%d", icent, ipt, icut));
    h1d_frg_original[icent][ipt]->SetName(Form("h1d_frg_original_cent%d_pt%d_icut%d", icent, ipt, icut));

    h2d_bkg[icent]->GetYaxis()->SetRangeUser(pt_lo[ipt], pt_hi[ipt]);
    h1d_bkg[icent][ipt] = (TH1F*)h2d_bkg[icent]->ProjectionX(Form("h1d_bkg_cent%d_pt%d_icut%d", icent, ipt, icut));
    h1d_bkg[icent][ipt]->SetName(Form("h1d_bkg_cent%d_pt%d_icut%d", icent, ipt, icut));
    h1d_bkg_original[icent][ipt] = (TH1F*)h2d_bkg[icent]->ProjectionX(Form("h1d_bkg_original_cent%d_pt%d_icut%d", icent, ipt, icut));
    h1d_bkg_original[icent][ipt]->SetName(Form("h1d_bkg_original_cent%d_pt%d_icut%d", icent, ipt, icut));

    h1d_frg[icent][ipt]->Sumw2();
    h1d_frg_original[icent][ipt]->Sumw2();
    h1d_bkg[icent][ipt]->Sumw2();
    h1d_bkg_original[icent][ipt]->Sumw2();
  }
}

void scale_bkg_pi0(int icent, int norm_window_option){
  if(norm_window_option < 1 || norm_window_option > NORM_WINDOW_COUNT){
    cout << "Bad normalization-window option " << norm_window_option
         << "; choose 1--" << NORM_WINDOW_COUNT << endl;
    exit(1);
  }
  const double norm_lo = NORM_PI0_LO[norm_window_option - 1];
  const double norm_hi = NORM_PI0_HI[norm_window_option - 1];
  cout << "Using pi0 BG normalization window " << norm_window_option
       << ": " << norm_lo << " < m_eeg < " << norm_hi << " GeV" << endl;
  double s = -999.;
  double bin_width = 0.0;
  int normbin_lo, normbin_hi;
  for(int ipt = 0; ipt < ptbin; ++ipt){
    bin_width = h1d_frg[icent][ipt]->GetBinWidth(1);
    normbin_lo = h1d_frg[icent][ipt]->FindBin(norm_lo + 0.01 * bin_width);
    normbin_hi = h1d_frg[icent][ipt]->FindBin(norm_hi - 0.01 * bin_width);
    if(h1d_bkg[icent][ipt]->Integral(normbin_lo, normbin_hi) == 0) s = 0;
    else s = h1d_frg[icent][ipt]->Integral(normbin_lo, normbin_hi) / h1d_bkg[icent][ipt]->Integral(normbin_lo, normbin_hi);
    h1d_bkg[icent][ipt]->Scale(s);
  }
}

void frg_to_bkg_ratio(int icent, int icut){
  for(int ipt = 0; ipt < ptbin; ipt++){
    frg_bkg_ratio[icent][ipt] = (TH1F*)h1d_frg[icent][ipt]->Clone(Form("frg_bkg_ratio_cent%d_pt%d_icut%d", icent, ipt, icut));
    for(int ibin = 1; ibin <= frg_bkg_ratio[icent][ipt]->GetNbinsX(); ++ibin){
      double frg_content = h1d_frg[icent][ipt]->GetBinContent(ibin);
      double bkg_content = h1d_bkg[icent][ipt]->GetBinContent(ibin);
      if(bkg_content > 0 && frg_content > 0){
        double ratio = frg_content / bkg_content;
        double frg_err = h1d_frg[icent][ipt]->GetBinError(ibin);
        double bkg_err = h1d_bkg[icent][ipt]->GetBinError(ibin);
        frg_bkg_ratio[icent][ipt]->SetBinContent(ibin, ratio);
        frg_bkg_ratio[icent][ipt]->SetBinError(ibin, ratio * sqrt(pow(frg_err / frg_content, 2.0) + pow(bkg_err / bkg_content, 2.0)));
      }
      else{
        // This is not a measured ratio.  Keep the display histogram empty;
        // the fit below is made with a TGraphErrors containing valid bins only.
        frg_bkg_ratio[icent][ipt]->SetBinContent(ibin, 0);
        frg_bkg_ratio[icent][ipt]->SetBinError(ibin, 0);
      }
    }
  }
}

void draw_plots_pi0(int icent, int icut, const char* cut_name, int residual_fit_order){
  if(residual_fit_order != 1 && residual_fit_order != 2){
    cout << "Bad residual-fit order " << residual_fit_order
         << "; choose 1 (linear) or 2 (quadratic)" << endl;
    exit(1);
  }
  gStyle->SetOptStat(0);
  TCanvas* cc = new TCanvas(Form("cc_pi0_cent%d_icut%d", icent, icut), "cc", 600, 600);
  float min = 0, max = 1, diff = 0;
  for(int ipt = 0; ipt < ptbin; ++ipt){
    cc->cd();
    gPad->SetLeftMargin(0.10);
    gPad->SetRightMargin(0.035);
    gPad->SetBottomMargin(0.10);
    gPad->SetTopMargin(0.05);
    gPad->SetTicks(1, 1);
    gPad->SetGrid(0, 0);
    gPad->SetLogy(0);
    max = h1d_frg[icent][ipt]->GetMaximum();
    TH2F htemp_top("htemp_top", "", 70, 0, 0.7, 10, 0, 1.3 * max);
    htemp_top.Draw();
    htemp_top.GetXaxis()->SetTitle("m_{eeg} [GeV]");
    h1d_frg[icent][ipt]->SetMarkerColor(kBlue);
    h1d_frg[icent][ipt]->SetLineColor(kBlue);
    h1d_frg[icent][ipt]->SetMarkerSize(0.3);
    h1d_frg[icent][ipt]->Draw("same");
    h1d_bkg[icent][ipt]->SetMarkerColor(kRed);
    h1d_bkg[icent][ipt]->SetLineColor(kRed);
    h1d_bkg[icent][ipt]->SetMarkerSize(0.3);
    h1d_bkg[icent][ipt]->Draw("same");
    TLegend leg_eeg(0.63, 0.6, 0.89, 0.7);
    leg_eeg.SetBorderSize(0);
    leg_eeg.SetTextSize(0.035);
    leg_eeg.SetFillStyle(0);
    leg_eeg.AddEntry(h1d_frg[icent][ipt], "frg pairs", "l");
    leg_eeg.AddEntry(h1d_bkg[icent][ipt], "bkg pairs", "l");
    leg_eeg.Draw("same");
    TLatex* tl_eeg = new TLatex();
    tl_eeg->SetTextAlign(11);
    tl_eeg->SetTextSize(0.03);
    tl_eeg->DrawLatexNDC(0.4, 0.88, Form("Run12 Cu+Au @ 200GeV, %.0f - %.0f%%", cent_lo[icent], cent_hi[icent]));
    tl_eeg->DrawLatexNDC(0.4, 0.84, Form("%.1f < p^{ee}_{T} < %.1fGeV      %s cut, icut%d", pt_lo[ipt], pt_hi[ipt], cut_name, icut));
    tl_eeg->DrawLatexNDC(0.4, 0.80, "FG & BG from photon conversions");
    cc->Print(Form("./plot_%s/fg_photon_eegmass%d_%d_icut%d.pdf", cut_name, icent, ipt, icut));
    delete tl_eeg;
  }

  for(int ipt = 0; ipt < ptbin; ++ipt){
    h1d_signal[icent][ipt] = (TH1F*)h1d_frg[icent][ipt]->Clone(Form("h1d_signal_cent%d_pt%d_icut%d", icent, ipt, icut));
    for(int ibin = 1; ibin <= h1d_signal[icent][ipt]->GetNbinsX(); ++ibin){
      double temp_content = h1d_frg[icent][ipt]->GetBinContent(ibin);
      double temp_content_err = h1d_frg[icent][ipt]->GetBinError(ibin);
      if(temp_content == 0) temp_content_err = 1;
      temp_content -= h1d_bkg[icent][ipt]->GetBinContent(ibin);
      temp_content_err = sqrt(pow(temp_content_err, 2.0) + pow(h1d_bkg[icent][ipt]->GetBinError(ibin), 2.0));
      h1d_signal[icent][ipt]->SetBinContent(ibin, temp_content);
      h1d_signal[icent][ipt]->SetBinError(ibin, temp_content_err);
    }
    if(h1d_frg[icent][ipt]->GetEntries() <= 0) continue;

    frg_bkg_ratio[icent][ipt]->GetXaxis()->SetRangeUser(0.04, 0.4);
    h1d_fit_ratio[icent][ipt] = (TH1F*)frg_bkg_ratio[icent][ipt]->Clone(Form("h1d_fit_ratio_%d_%d_icut%d", icent, ipt, icut));

    // Fit only bins in which both FG and scaled BG are positive.  Artificial
    // ratio=0 points must not constrain the residual-background model.
    TGraphErrors* ratio_fit_points = new TGraphErrors();
    ratio_fit_points->SetName(Form("ratio_fit_points_cent%d_pt%d_icut%d", icent, ipt, icut));
    int valid_sideband_points = 0;
    for(int ibin = 1; ibin <= frg_bkg_ratio[icent][ipt]->GetNbinsX(); ++ibin){
      const double mass = frg_bkg_ratio[icent][ipt]->GetBinCenter(ibin);
      const double frg_content = h1d_frg[icent][ipt]->GetBinContent(ibin);
      const double bkg_content = h1d_bkg[icent][ipt]->GetBinContent(ibin);
      const double ratio_error = frg_bkg_ratio[icent][ipt]->GetBinError(ibin);
      if(mass < RESIDUAL_FIT_LO || mass > RESIDUAL_FIT_HI) continue;
      if(frg_content <= 0 || bkg_content <= 0 || ratio_error <= 0) continue;
      const int point = ratio_fit_points->GetN();
      ratio_fit_points->SetPoint(point, mass, frg_bkg_ratio[icent][ipt]->GetBinContent(ibin));
      ratio_fit_points->SetPointError(point, 0.0, ratio_error);
      if(!((mass >= peak_lo1 && mass < peak_hi1) ||
           (mass >= peak_lo2 && mass < peak_hi2))) ++valid_sideband_points;
    }

    const int npar = residual_fit_order + 1;
    TF1* fit_ratio = new TF1(Form("fit_ratio_cent%d_pt%d_icut%d", icent, ipt, icut),
                             residual_fit_order == 1 ? fline1_pi0 : fline2_pi0,
                             RESIDUAL_FIT_LO, RESIDUAL_FIT_HI, npar);
    reject = kTRUE;
    TFitResultPtr fit_result = ratio_fit_points->Fit(fit_ratio, "QRS");
    reject = kFALSE;
    const bool fit_ok = fit_result.Get() && int(fit_result) == 0 && fit_result->IsValid()
                        && fit_result->CovMatrixStatus() >= 2
                        && valid_sideband_points > npar;
    if(!fit_ok){
      cout << "Residual-ratio fit failed: icent=" << icent << ", ipt=" << ipt
           << ", icut=" << icut << ", order=" << residual_fit_order
           << ", valid sideband points=" << valid_sideband_points
           << ", status=" << int(fit_result) << endl;
    }

    max = 1.1;
    min = 0.0;
    TH2F* htemp = new TH2F(Form("htemp_ratio_cent%d_pt%d_icut%d", icent, ipt, icut), "", 100, 0.0, 0.4, 40, min, max);
    htemp->Draw();
    htemp->GetXaxis()->SetTitle("m_{eeg} [GeV]");
    htemp->GetYaxis()->SetTitle("ratio");
    frg_bkg_ratio[icent][ipt]->SetMarkerColor(kBlue);
    frg_bkg_ratio[icent][ipt]->SetLineColor(kBlue);
    frg_bkg_ratio[icent][ipt]->SetMarkerSize(0.3);
    ratio_fit_points->SetMarkerColor(kBlue);
    ratio_fit_points->SetLineColor(kBlue);
    ratio_fit_points->SetMarkerStyle(20);
    ratio_fit_points->SetMarkerSize(0.5);
    ratio_fit_points->Draw("P SAME");
    if(fit_ok){
      fit_ratio->SetLineStyle(2);
      fit_ratio->SetLineWidth(1);
      fit_ratio->SetLineColor(kRed);
      fit_ratio->Draw("same");
    }
    TLegend* leg_ratio = new TLegend(0.66, 0.75, 0.92, 0.88);
    leg_ratio->SetBorderSize(0);
    leg_ratio->SetTextSize(0.03);
    leg_ratio->SetFillStyle(0);
    leg_ratio->AddEntry(ratio_fit_points, "frg/scaled bkg", "p");
    if(fit_ok) leg_ratio->AddEntry(fit_ratio, Form("order-%d ratio fit", residual_fit_order), "l");
    leg_ratio->Draw("same");
    TLatex* tl_ratio = new TLatex();
    tl_ratio->SetTextAlign(11);
    tl_ratio->SetTextSize(0.03);
    tl_ratio->DrawLatexNDC(0.2, 0.84, Form("Run12 Cu+Au @ 200GeV, %.0f - %.0f%%", cent_lo[icent], cent_hi[icent]));
    tl_ratio->DrawLatexNDC(0.2, 0.80, Form("%.1f < p^{ee}_{T} < %.1fGeV      %s cut, icut%d", pt_lo[ipt], pt_hi[ipt], cut_name, icut));
    tl_ratio->DrawLatexNDC(0.2, 0.76, "FG/scaled_BG ratio and the fit");
    cc->Print(Form("./plot_%s/frg_bkg_ratio_%d_%d_icut%d.pdf", cut_name, icent, ipt, icut));

    if(!fit_ok){
      nincl_pi0[icent][ipt] = 0.0;
      nincl_pi0_err[icent][ipt] = 0.0;
      delete ratio_fit_points;
      delete fit_ratio;
      delete htemp;
      delete leg_ratio;
      delete tl_ratio;
      continue;
    }

    double bin_width = h1d_frg[icent][ipt]->GetBinWidth(1);
    int pi0bin_lo = h1d_frg[icent][ipt]->FindBin(get_mass_pi0_lo(icut) + 0.01 * bin_width);
    int pi0bin_hi = h1d_frg[icent][ipt]->FindBin(get_mass_pi0_hi(icut) - 0.01 * bin_width);
    double frg = 0.0;
    double bkg = 0.0;
    double frg_err = 0.0;
    double corrected_bkg_err2 = 0.0;
    double residual = 0.0;
    std::vector<double> fit_gradient(npar, 0.0);
    for(int ibin = pi0bin_lo; ibin < pi0bin_hi + 1; ++ibin){
      const double mass = h1d_signal[icent][ipt]->GetBinCenter(ibin);
      const double ratio_correction = fit_ratio->Eval(mass);
      const double bin_bkg = h1d_bkg[icent][ipt]->GetBinContent(ibin);
      frg += h1d_frg[icent][ipt]->GetBinContent(ibin);
      frg_err += pow(h1d_frg[icent][ipt]->GetBinError(ibin), 2.0);
      bkg += bin_bkg;
      corrected_bkg_err2 += pow(ratio_correction * h1d_bkg[icent][ipt]->GetBinError(ibin), 2.0);
      residual += (ratio_correction - 1.0) * bin_bkg;
      double mass_power = 1.0;
      for(int ipar = 0; ipar < npar; ++ipar){
        fit_gradient[ipar] += bin_bkg * mass_power;
        mass_power *= mass;
      }
    }
    frg_err = sqrt(frg_err);
    double fit_variance = 0.0;
    for(int ipar = 0; ipar < npar; ++ipar){
      for(int jpar = 0; jpar < npar; ++jpar){
        fit_variance += fit_gradient[ipar] * fit_result->CovMatrix(ipar, jpar) * fit_gradient[jpar];
      }
    }
    if(fit_variance < 0.0) fit_variance = 0.0;
    nincl_pi0[icent][ipt] = frg - bkg - residual;
    nincl_pi0_err[icent][ipt] = sqrt(frg_err * frg_err + corrected_bkg_err2 + fit_variance);
    nincl_pi0[icent][ipt] = nincl_pi0[icent][ipt] / pt_diff[ipt];
    nincl_pi0_err[icent][ipt] = nincl_pi0_err[icent][ipt] / pt_diff[ipt];

    h1d_signal_pi0[icent][ipt] = (TH1F*)h1d_signal[icent][ipt]->Clone(Form("h1d_signal_pi0_cent%d_pt%d_icut%d", icent, ipt, icut));
    h1d_signal_pi0[icent][ipt]->Reset("ICSEM");
    h1d_signal_pi0[icent][ipt]->GetXaxis()->SetRangeUser(0.0, 0.4);

    int plotbin_lo = h1d_frg[icent][ipt]->FindBin(0.05);
    int plotbin_hi = h1d_frg[icent][ipt]->FindBin(0.35);
    for(int ibin = plotbin_lo; ibin < plotbin_hi + 1; ++ibin){
      double residual_bin = (fit_ratio->Eval(h1d_signal[icent][ipt]->GetBinCenter(ibin)) - 1.0) * h1d_bkg[icent][ipt]->GetBinContent(ibin);
      h1d_signal_pi0[icent][ipt]->SetBinContent(ibin, h1d_signal[icent][ipt]->GetBinContent(ibin) - residual_bin);
      h1d_signal_pi0[icent][ipt]->SetBinError(ibin, sqrt(pow(h1d_frg[icent][ipt]->GetBinError(ibin), 2.0) + pow(h1d_bkg[icent][ipt]->GetBinError(ibin), 2.0)));
    }

    max = h1d_signal_pi0[icent][ipt]->GetMaximum();
    min = h1d_signal_pi0[icent][ipt]->GetMinimum();
    diff = max - min;
    gPad->SetLeftMargin(0.13);
    gPad->SetRightMargin(0.08);
    gPad->SetBottomMargin(0.10);
    gPad->SetTopMargin(0.10);
    gPad->SetTicks(1, 1);
    gPad->SetGrid(0, 0);
    TH2F* htemp_counts = new TH2F(Form("htemp_counts_cent%d_pt%d_icut%d", icent, ipt, icut), "", 10, 0.0, 0.4, 10, min, max + diff * 0.3);
    htemp_counts->Draw();
    htemp_counts->GetXaxis()->SetTitle("m_{eeg} [GeV]");
    htemp_counts->GetYaxis()->SetTitleOffset(1.8);
    h1d_signal_pi0[icent][ipt]->SetMarkerColor(kBlue);
    h1d_signal_pi0[icent][ipt]->SetLineColor(kBlue);
    h1d_signal_pi0[icent][ipt]->SetMarkerSize(0.3);
    h1d_signal_pi0[icent][ipt]->Draw("same");
    TLatex* tl_counts = new TLatex();
    tl_counts->SetTextAlign(11);
    tl_counts->SetTextSize(0.03);
    tl_counts->DrawLatexNDC(0.2, 0.84, Form("Run12 Cu+Au @ 200GeV, %.0f - %.0f%%", cent_lo[icent], cent_hi[icent]));
    tl_counts->DrawLatexNDC(0.2, 0.80, Form("%.1f < p^{ee}_{T} < %.1fGeV      %s cut, icut%d", pt_lo[ipt], pt_hi[ipt], cut_name, icut));
    cc->Print(Form("./plot_%s/counts_%d_%d_icut%d.pdf", cut_name, icent, ipt, icut));

    delete htemp;
    delete htemp_counts;
    delete leg_ratio;
    delete tl_ratio;
    delete tl_counts;
    delete ratio_fit_points;
    delete fit_ratio;
  }

  h1d_raw_pi0[icent] = new TH1F(Form("h1d_raw_pi0_%d_icut%d", icent, icut), " ", 400, 0.0, 40.0);
  for(int ipt = 0; ipt < ptbin; ++ipt){
    int ibin = h1d_raw_pi0[icent]->FindBin(0.5 * (pt_hi[ipt] + pt_lo[ipt]) - 0.0001);
    h1d_raw_pi0[icent]->SetBinContent(ibin, nincl_pi0[icent][ipt]);
    h1d_raw_pi0[icent]->SetBinError(ibin, nincl_pi0_err[icent][ipt]);
  }

  gPad->SetLogy();
  max = h1d_raw_pi0[icent]->GetMaximum() * 10.0;
  min = pow(10.0, -1.0);
  TH2F* htemp_spectra = new TH2F(Form("htemp_spectra_cent%d_icut%d", icent, icut), "", 10, 0.0, 10.0, 10, min, max);
  htemp_spectra->Draw();
  //htemp_spectra->GetYaxis()->SetTitle("1/N_{evts} dN/dp_{T}");
  htemp_spectra->GetYaxis()->SetTitle("dN/dp_{T}");
  htemp_spectra->GetXaxis()->SetTitle("p_{T} [GeV/c]");
  h1d_raw_pi0[icent]->SetMarkerColor(kRed);
  h1d_raw_pi0[icent]->SetLineColor(kRed);
  h1d_raw_pi0[icent]->SetMarkerSize(0.8);
  h1d_raw_pi0[icent]->SetMarkerStyle(20);
  h1d_raw_pi0[icent]->Draw("PSAME");
  TLatex* tl_spectra = new TLatex();
  tl_spectra->SetTextAlign(11);
  tl_spectra->SetTextSize(0.03);
  tl_spectra->DrawLatexNDC(0.63, 0.80, Form("%.0f-%.0f, icut%d", cent_lo[icent], cent_hi[icent], icut));
  cc->Print(Form("./plot_%s/spectra_%d_icut%d.pdf", cut_name, icent, icut));
  delete tl_spectra;
  delete htemp_spectra;
  delete cc;
}

void ratio(int icut, const char* cut_name, TFile* fout){
  TH1F* h = new TH1F(Form("h_ratio_frame_icut%d", icut), "", 12, 0, 6);
  TCanvas* cc = new TCanvas(Form("c_ratio_icut%d", icut), "", 800, 800);
  TLegend* l = new TLegend(0.4, 0.75, 0.7, 0.9);
  TGraphErrors* pratio[centbin];

  for(int icent = 0; icent < centbin; ++icent){
    for(int ipt = 0; ipt < ptbin; ipt++){
      if(nincl_pi0[icent][ipt] == 0 || nincl_ee[icent][ipt] == 0){
        ratio_val[icent][ipt] = 0;
        ratio_err[icent][ipt] = 0;
      }
      else{
        ratio_val[icent][ipt] = nincl_ee[icent][ipt] / nincl_pi0[icent][ipt];
        ratio_err[icent][ipt] = ratio_val[icent][ipt] * sqrt(pow(nincl_err_ee[icent][ipt] / nincl_ee[icent][ipt], 2.0) + pow(nincl_pi0_err[icent][ipt] / nincl_pi0[icent][ipt], 2.0));
      }
    }
  }

  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  cc->cd();
  gPad->SetLeftMargin(0.15);
  gPad->SetRightMargin(0.035);
  gPad->SetBottomMargin(0.15);
  gPad->SetTopMargin(0.035);
  gPad->SetTicks(1, 1);
  gPad->SetGrid(0, 0);
  h->SetMinimum(0);
  h->SetMaximum(20);
  h->GetYaxis()->SetTitle("N_{incl}/N_{tag}");
  h->GetXaxis()->SetTitle("p_{T} [GeV]");
  h->Draw();

  fout->cd();
  for(int icent = 0; icent < centbin; icent++){
    pratio[icent] = new TGraphErrors(ptbin, pt_mid, ratio_val[icent], 0, ratio_err[icent]);
    pratio[icent]->SetName(Form("cent%d_icut%d", icent, icut));
    pratio[icent]->SetMarkerColor(icent + 1);
    pratio[icent]->SetLineColor(icent + 1);
    pratio[icent]->SetMarkerStyle(20);
    pratio[icent]->SetMarkerSize(1.5);
    pratio[icent]->Draw("PSAME");
    l->AddEntry(pratio[icent], Form("%s cut, icut%d, %.0f - %.0f%%", cut_name, icut, cent_lo[icent], cent_hi[icent]), "P");
    pratio[icent]->Write();
  }
  l->Draw("same");
  cc->Print(Form("./output/ratio_%s_icut%d.pdf", cut_name, icut));

  delete h;
  delete l;
  delete cc;
}

void dzed_11cuts_4cent(const char* inFile = "first_TTree.root", const char* cut_name = "dzed",
                       int residual_fit_order = 1, int norm_window_option = 1){
  read_ptbin();
  gSystem->mkdir(Form("ee_%s", cut_name), kTRUE);
  gSystem->mkdir(Form("plot_%s", cut_name), kTRUE);
  gSystem->mkdir("output", kTRUE);

  TFile* fin = new TFile(inFile, "READ");
  TFile* fout_ratio = new TFile(Form("./output/%s_allcuts.root", cut_name), "RECREATE");
  TFile* fout_pi0 = new TFile(Form("hist_pi0_%s_allcuts.root", cut_name), "RECREATE");

  for(int icut = 0; icut < cutbin; icut++){
    cout << "Processing icut = " << icut << endl;
    int input_icut = icut;
    //if(icut == 11 || icut == 12) input_icut = 0;
    reset_arrays();
    read_hist(fin, input_icut, cut_name);
    slice_pt(icut);
    scale_bg(icut, cut_name);
    draw_plots(icut, cut_name);
    draw_subtracted(icut, cut_name);

    for(int icent = 0; icent < centbin; icent++){
      read_pi0_hist(fin, input_icut, icent, cut_name);
      slice_pt_pi0(icent, icut);
      scale_bkg_pi0(icent, norm_window_option);
      frg_to_bkg_ratio(icent, icut);
      draw_plots_pi0(icent, icut, cut_name, residual_fit_order);
    }

    ratio(icut, cut_name, fout_ratio);

    fout_pi0->cd();
    for(int icent = 0; icent < centbin; icent++){
      for(int ipt = 0; ipt < ptbin; ++ipt){
        if(h1d_signal_pi0[icent][ipt]) h1d_signal_pi0[icent][ipt]->Write();
      }
    }
  }

  fout_ratio->Close();
  fout_pi0->Close();
  fin->Close();
}


// ROOT usage example:
//   .x dzed_11cuts_5cent.C("first_TTree.root", "dzed", 2, 1)
// residual_fit_order: 1 = linear, 2 = quadratic.
// norm_window_option:  1 = [0.20,0.35], 2 = [0.20,0.40],
//                      3 = [0.22,0.43], 4 = [0.25,0.43] GeV.
void dzed_11cuts_5cent(const char* inFile = "first_TTree.root", const char* cut_name = "dzed",
                       int residual_fit_order = 1, int norm_window_option = 1){
  dzed_11cuts_4cent(inFile, cut_name, residual_fit_order, norm_window_option);
}

void dzed(const char* inFile = "first_TTree.root", const char* cut_name = "dzed",
          int residual_fit_order = 1, int norm_window_option = 1){
  dzed_11cuts_4cent(inFile, cut_name, residual_fit_order, norm_window_option);
}
