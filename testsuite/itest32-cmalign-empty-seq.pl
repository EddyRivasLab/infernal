#! /usr/bin/perl

# Test that cmalign fails a sequence with no residues with one clear
# error (exit status 1), on every alignment path, instead of aborting
# in a band deriver. --p7band and --hmm --p7kmerchain-fbvit used to
# abort (exit 134) with an exception from p7_GTrace().
#
#  1. CM alignment: default, --p7band, serial and threaded.
#  2. HMM-only alignment: --hmm, --hmm --p7kmerchain --p7kmerchain-fbvit,
#     serial and threaded.
#  3. An empty sequence among normal ones: the run fails the same way
#     and writes no alignment.
#
# Usage:    ./itest32-cmalign-empty-seq.pl <builddir> <srcdir> <tmpfile prefix>
# Example:  ./itest32-cmalign-empty-seq.pl ..         ..       tmpfoo
#
# EPN, Mon Dec 28 2026 (w/Claude)
# brief 26_0821-245

BEGIN {
    $builddir = shift;
    $srcdir   = shift;
    $tmppfx   = shift;
}

use strict;
use warnings;

our ($builddir, $srcdir, $tmppfx);

for my $prog ("cmbuild", "cmalign") {
    if (! -x "$builddir/src/$prog") { die "FAIL: didn't find $prog binary in $builddir/src\n"; }
}

my $cm    = "$tmppfx.cm";
my $empty = "$tmppfx.empty.fa";
my $mixed = "$tmppfx.mixed.fa";
`$builddir/src/cmbuild -F $cm $srcdir/testsuite/trna-2.sto > /dev/null 2>&1`;
if ($? != 0) { die "FAIL: cmbuild failed\n"; }

open(my $efh, ">", $empty) || die "FAIL: couldn't open $empty\n";
print $efh ">empty\n";
close $efh;
open(my $mfh, ">", $mixed) || die "FAIL: couldn't open $mixed\n";
print $mfh ">tRNA-1\nGGCAGUAUAGGCCAGUGGAGGCCGUCUGUUUGCUAAGCAGAAGGUGGUGAUUCAACUCCACUUACUGCCU\n";
print $mfh ">empty\n";
print $mfh ">tRNA-1b\nGGCAGUAUAGGCCAGUGGAGGCCGUCUGUUUGCUAAGCAGAAGGUGGUGAUUCAACUCCACUUACUGCCU\n";
close $mfh;

for my $cpu ("--cpu 0", "--cpu 2") {
    refused("$cpu",                                         $empty);
    refused("$cpu --p7band",                                $empty);
    refused("$cpu --hmm",                                   $empty);
    refused("$cpu --hmm --p7kmerchain --p7kmerchain-fbvit", $empty);
    refused("$cpu",                                         $mixed);
    refused("$cpu --hmm",                                   $mixed);
}

unlink $cm, $empty, $mixed;
print "ok\n";
exit 0;

# cmalign <opts> on <seqfile> must exit 1 with the empty-sequence error and print no alignment
sub refused {
    my ($opts, $seqfile) = @_;
    my $out = "$tmppfx.out";
    my $err = "$tmppfx.err";
    `$builddir/src/cmalign $opts $cm $seqfile > $out 2> $err`;
    my $rc = $?;
    open(my $fh, "<", $err) || die "FAIL: couldn't open $err\n";
    my $msg = join("", <$fh>); close $fh;
    my $outsize = -s $out;
    unlink $out, $err;
    if (($rc & 127) != 0) { die "FAIL: cmalign $opts on $seqfile crashed (signal " . ($rc & 127) . "):\n$msg"; }
    if (($rc >> 8) != 1)  { die "FAIL: cmalign $opts on $seqfile exited " . ($rc >> 8) . ", expected 1:\n$msg"; }
    if ($msg !~ /sequence empty has length 0; cmalign cannot align an empty sequence/) { die "FAIL: cmalign $opts on $seqfile: unexpected error:\n$msg"; }
    if ($outsize)         { die "FAIL: cmalign $opts on $seqfile printed an alignment\n"; }
}
