#!/usr/local/bin/perl
#
for (my $d = 0; $d <= 12; $d++) {
    my $dir    = "/gpfs/mnt/gpfs02/phenix/plhf/plhf1/tongzhouguo/pro_2d_Ntag/deadmap_new/output$d";
    my $output = "$dir/first_TTree.root";
unlink $output if -e $output;

    my $status = system("hadd", $output, glob("$dir/*.root"));

    if ($status != 0) {
        warn "hadd failed for output$d\n";
    }
}
