#! /usr/bin/perl

# Check cmalign's full-length bonus in truncated alignment (--trbonus).
#
# Truncated alignment gives every (start, end) fragment, including full
# length, the same prior, so it can call a full-length sequence
# truncated. --trbonus <x> (default 4) adds x bits to full-length
# alignments when cmalign chooses between full-length and truncated
# alignment; --trbonus 0 is the v1.1 behavior.
#
# The sequence is a full-length tRNA emitted from tRNA.c.cm (global
# mode) that is aligned 3'-truncated with --trbonus 0, and full length
# (cm from 1 to 71, trunc "no") already with --trbonus 2, so the test
# has a 2-bit margin. The test fails if the default does not give the
# full-length alignment, if --trbonus 0 does not give the truncated one,
# if the default's reported score (which includes the bonus) is not
# higher, or if --trbonus is accepted with --notrunc.
#
# Usage:    ./itest33-trbonus.pl <builddir> <srcdir> <tmpfile prefix>
# Example:  ./itest33-trbonus.pl ..         ..       tmpfoo
#
# EPN, Wed Dec 30 2026 (w/Claude)

BEGIN {
    $builddir = shift;
    $srcdir   = shift;
    $tmppfx   = shift;
}
use lib "$srcdir/testsuite";  # The BEGIN is necessary to make this work: sets $srcdir at compile-time
use i1;

if (! -x "$builddir/src/cmalign") { die "FAIL: didn't find cmalign binary in $builddir/src\n"; }
$cmfile = "$srcdir/testsuite/tRNA.c.cm";
if (! -e $cmfile) { die "FAIL: didn't find $cmfile\n"; }

open(OUT, ">$tmppfx.fa") || die "FAIL: couldn't open $tmppfx.fa for write\n";
print OUT ">full-length-tRNA\nCGCCCUGUAGCUUAAUUCAAGAGUCAUACGCUUCGGAGGUAUAGAUAAGCUAUCAGAUACGUCAAAGCGU\n";
close(OUT);

# returns (cm from, cm to, trunc, bit sc) for the one sequence
sub run_cmalign {
    my ($opts) = @_;
    my $output = `$builddir/src/cmalign --cpu 0 $opts -o $tmppfx.stk $cmfile $tmppfx.fa 2>&1`;
    if ($? != 0)               { die "FAIL: cmalign $opts failed\n"; }
    if ($output !~ /\n\# CPU/) { die "FAIL: cmalign $opts output incomplete\n"; }
    foreach my $line (split(/\n/, $output)) {
        if ($line =~ /^\#/ || $line !~ /\S/) { next; }
        my @fA = split(/\s+/, $line);
        if ($fA[0] eq "") { shift @fA; }
        if (scalar(@fA) > 7 && $fA[1] eq "full-length-tRNA") { return ($fA[3], $fA[4], $fA[5], $fA[6]); }
    }
    die "FAIL: no result line from cmalign $opts\n";
}

($from0, $to0, $tr0, $sc0) = run_cmalign("--trbonus 0");
($from2, $to2, $tr2, $sc2) = run_cmalign("--trbonus 2");
($fromd, $tod, $trd, $scd) = run_cmalign("");

if ($tr0 eq "no")                                  { die "FAIL: --trbonus 0 aligned the sequence full length (expected a truncated alignment)\n"; }
if ($tr2 ne "no" || $from2 != 1 || $to2 != 71)   { die "FAIL: --trbonus 2 gave $tr2 $from2-$to2 (expected full length, 1-71)\n"; }
if ($trd ne "no" || $fromd != 1 || $tod != 71)   { die "FAIL: default gave $trd $fromd-$tod (expected full length, 1-71)\n"; }
if ($scd <= $sc0)                                 { die "FAIL: default score $scd is not higher than the --trbonus 0 score $sc0\n"; }

# --trbonus is incompatible with --notrunc
$output = `$builddir/src/cmalign --notrunc --trbonus 4 -o $tmppfx.stk $cmfile $tmppfx.fa 2>&1`;
if ($? == 0) { die "FAIL: cmalign accepted --trbonus with --notrunc\n"; }

foreach $tmpfile ("$tmppfx.fa", "$tmppfx.stk") { unlink $tmpfile if -e $tmpfile; }

print "ok\n";
exit 0;
