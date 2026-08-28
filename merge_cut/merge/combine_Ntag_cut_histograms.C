#include <iostream>
#include <TFile.h>
#include <TKey.h>
#include <TObject.h>
#include <TH1.h>
#include <TString.h>

using namespace std;

void combine_Ntag_cut_histograms(
  const char* baseDir = "/gpfs/mnt/gpfs02/phenix/plhf/plhf1/tongzhouguo/pro_2d_Ntag/deadmap_new",
  const char* outFile = "first_TTree.root"
){
  TFile* fout = new TFile(outFile, "RECREATE");

  for(int icut = 0; icut <= 12; icut++){
    TString inFile = Form("%s/output%d/first_TTree.root", baseDir, icut);
    TFile* fin = new TFile(inFile.Data(), "READ");

    if(!fin || fin->IsZombie()){
      cout << "Cannot open " << inFile << endl;
      continue;
    }

    cout << "Reading " << inFile << endl;

    TIter next(fin->GetListOfKeys());
    TKey* key;
    while((key = (TKey*)next())){
      TObject* obj = key->ReadObj();
      if(!obj->InheritsFrom("TH1")) continue;

      TH1* h = (TH1*)obj;
      TH1* hnew = (TH1*)h->Clone(Form("%s_icut%d", h->GetName(), icut));
      hnew->SetDirectory(0);

      fout->cd();
      hnew->Write();
    }

    fin->Close();
  }

  fout->Close();
}
