#!/usr/local/bin/perl
{
        system("hadd ./modify_cut/first_TTree.root ./modify_cut/output/*.root");   
	system("hadd ./cut1/first_TTree.root ./cut1/output/*.root");
        system("hadd ./cut2/first_TTree.root ./cut2/output/*.root");
        system("hadd ./cut3/first_TTree.root ./cut3/output/*.root");
        system("hadd ./cut4/first_TTree.root ./cut4/output/*.root");
        system("hadd ./cut5/first_TTree.root ./cut5/output/*.root");
        system("hadd ./cut6/first_TTree.root ./cut6/output/*.root");
        system("hadd ./cut7/first_TTree.root ./cut7/output/*.root");
        system("hadd ./cut8/first_TTree.root ./cut8/output/*.root");
        system("hadd ./cut9/first_TTree.root ./cut9/output/*.root");

}
