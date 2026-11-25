#! /usr/bin/perl

# Test how cmbuild and cmconvert --upgrade calibrate the glocal Forward
# filter stats of a lower-entropy CM (an entropy-modified CM with
# basepairs whose relative entropy is below the default target), and
# what they say about it:
#
# 1. cmbuild --eset 0.2 on Vault.sto (filter mean match relative entropy
#    about 0.06 bits, below the lower-entropy predictor's 0.10 limit):
#    the stats are simulated. One NOTE line, and the same CM file as the
#    same build with --Esim (apart from DATE and COM lines).
# 2. cmbuild --ere 0.3 on Vault.sto (relative entropy just below the
#    default target; filter mean_H about 0.45 bits, clen 99, inside the
#    predictor's domain): the stats are predicted. No NOTE, a filter
#    lambda equal to the lower-entropy predictor's (0.47987), and an
#    EFP7GF line that differs from the --Esim build's.
# 3. A default build prints no such NOTE.
# 4. The CMs from 1 and 2, written in INFERNAL1/a and converted back with
#    cmconvert --upgrade, get the same EFP7GF and EHP7GF lines as cmbuild
#    wrote, with one NOTE on stderr for 1 and none for 2.
#
# Usage:    ./itest27-lowre-esim.pl <builddir> <srcdir> <tmpfile prefix>
# Example:  ./itest27-lowre-esim.pl ..         ..       tmpfoo
#
# EPN, Tue Nov 24 2026 (w/Claude)
# brief 26_0824-099; the predicted case (2) added by brief 26_0824-102

BEGIN {
    $builddir = shift;
    $srcdir   = shift;
    $tmppfx   = shift;
}

use strict;
use warnings;

our ($builddir, $srcdir, $tmppfx);

for my $prog ("cmbuild", "cmconvert") {
    if (! -x "$builddir/src/$prog") { die "FAIL: didn't find $prog binary in $builddir/src\n"; }
}
my $aln = "$srcdir/testsuite/Vault.sto";
if (! -e $aln) { die "FAIL: didn't find $aln\n"; }

my @tmpfiles = ();
sub tmp { my $f = "$tmppfx.$_[0]"; push @tmpfiles, $f; unlink $f if -e $f; return $f; }

my $note = qr/^# NOTE: Vault: relative entropy \S+ bits is below the default target \S+ bits; glocal Fwd filter stats simulated/;
my $err  = tmp("err");

# 1.
my ($cm_lo, $out_lo)   = (tmp("lo.cm"),   tmp("lo.out"));
my ($cm_loes, $out_le) = (tmp("loes.cm"), tmp("loes.out"));
`$builddir/src/cmbuild --cpu 1 --eset 0.2 -F $cm_lo $aln > $out_lo 2> $err`;
if ($? != 0) { die "FAIL: subtest 1: cmbuild --eset 0.2 failed:\n" . slurp($err); }
my $n = grep { $_ =~ $note } read_lines($out_lo);
if ($n != 1) { die "FAIL: subtest 1: cmbuild --eset 0.2 printed $n NOTE lines, expected 1\n"; }
`$builddir/src/cmbuild --cpu 1 --eset 0.2 --Esim -F $cm_loes $aln > $out_le 2> $err`;
if ($? != 0) { die "FAIL: subtest 1: cmbuild --eset 0.2 --Esim failed:\n" . slurp($err); }
if (strip($cm_lo) ne strip($cm_loes)) { die "FAIL: subtest 1: cmbuild --eset 0.2 and --eset 0.2 --Esim wrote different CMs\n"; }

# 2.
my ($cm_pr, $out_pr)   = (tmp("pr.cm"),   tmp("pr.out"));
my ($cm_pres, $out_pe) = (tmp("pres.cm"), tmp("pres.out"));
`$builddir/src/cmbuild --cpu 1 --ere 0.3 -F $cm_pr $aln > $out_pr 2> $err`;
if ($? != 0) { die "FAIL: subtest 2: cmbuild --ere 0.3 failed:\n" . slurp($err); }
if (grep { $_ =~ /below the default target/ } read_lines($out_pr)) { die "FAIL: subtest 2: cmbuild --ere 0.3 printed the NOTE\n"; }
my ($lambda) = map { /^EFP7GF\s+\S+\s+(\S+)/ ? $1 : () } read_lines($cm_pr);
if (! defined $lambda || abs($lambda - 0.47987) > 0.0005) { die "FAIL: subtest 2: cmbuild --ere 0.3 filter lambda " . (defined $lambda ? $lambda : "missing") . ", expected 0.47987\n"; }
`$builddir/src/cmbuild --cpu 1 --ere 0.3 --Esim -F $cm_pres $aln > $out_pe 2> $err`;
if ($? != 0) { die "FAIL: subtest 2: cmbuild --ere 0.3 --Esim failed:\n" . slurp($err); }
if (efp7gf($cm_pr) eq efp7gf($cm_pres)) { die "FAIL: subtest 2: cmbuild --ere 0.3 wrote the --Esim EFP7GF line\n"; }

# 3.
my ($cm_def, $out_def) = (tmp("def.cm"), tmp("def.out"));
`$builddir/src/cmbuild --cpu 1 -F $cm_def $aln > $out_def 2> $err`;
if ($? != 0) { die "FAIL: subtest 3: default cmbuild failed:\n" . slurp($err); }
if (grep { $_ =~ /below the default target/ } read_lines($out_def)) { die "FAIL: subtest 3: default build printed the NOTE\n"; }

# 4.
foreach my $c ([$cm_lo, 1, "--eset 0.2"], [$cm_pr, 0, "--ere 0.3"]) {
  my ($cm, $nexp, $desc) = @$c;
  my ($cm1a, $cmup) = (tmp("1a.cm"), tmp("up.cm"));
  `$builddir/src/cmconvert --outfmt 1/a $cm > $cm1a 2> $err`;
  if ($? != 0) { die "FAIL: subtest 4 ($desc): cmconvert --outfmt 1/a failed:\n" . slurp($err); }
  `$builddir/src/cmconvert --cpu 1 --upgrade $cm1a > $cmup 2> $err`;
  if ($? != 0) { die "FAIL: subtest 4 ($desc): cmconvert --upgrade failed:\n" . slurp($err); }
  $n = grep { $_ =~ $note } read_lines($err);
  if ($n != $nexp) { die "FAIL: subtest 4 ($desc): cmconvert --upgrade printed $n NOTE lines, expected $nexp\n"; }
  if (hmmstats($cmup) ne hmmstats($cm)) { die "FAIL: subtest 4 ($desc): cmconvert --upgrade EFP7GF/EHP7GF differ from cmbuild's:\n" . hmmstats($cm) . hmmstats($cmup); }
}

foreach my $f (@tmpfiles) { unlink $f if -e $f; }
print "ok\n";
exit 0;

sub read_lines { my ($f) = @_; open(my $fh, "<", $f) || die "FAIL: couldn't open $f\n"; my @l = <$fh>; close $fh; return @l; }
sub slurp      { return join("", read_lines($_[0])); }
sub strip      { return join("", grep { $_ !~ /^(DATE|COM)\s/ } read_lines($_[0])); }
sub efp7gf     { return join("", grep { $_ =~ /^EFP7GF\s/ } read_lines($_[0])); }
sub hmmstats   { return join("", grep { $_ =~ /^(EFP7GF|EHP7GF)\s/ } read_lines($_[0])); }
