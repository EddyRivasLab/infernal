#! /usr/bin/perl

# Test how cmbuild chooses, or withholds, the CM E-value parameters it
# predicts (fastcal), from the model rather than the options:
#
# 1. Options that leave the model default-like give the default
#    build's CM file (apart from DATE and COM lines), E-value
#    parameters included: --ere 0.59 on Vault.sto (its default target),
#    and --enone and a below-floor --ere 0.3 on se.sto (3 sequences,
#    clen 24: default weighting already ends at eff seq # = nseq).
# 2. --eset prints a WARNING that predicted E-values are less certain,
#    and still writes E-value parameters; a default build prints no
#    such WARNING.
# 3. --eforce at an unreachable --ere target (--ere 2.0 on Vault.sto)
#    writes no ECM or NONULL3 lines and prints a WARNING.
# 4. A 0-bp model with clen > 300 (Plant_SRP.sto with --noss, clen
#    305): the default build has E-value parameters; an entropy-
#    modified build (--enone) has none and prints a WARNING. cmsearch
#    searches it by default (HMM-only), and refuses --nohmmonly.
#
# Usage:    ./itest28-fastcal-dispatch.pl <builddir> <srcdir> <tmpfile prefix>
# Example:  ./itest28-fastcal-dispatch.pl ..         ..       tmpfoo
#
# EPN, Wed Nov 25 2026 (w/Claude)
# brief 26_0823-031

BEGIN {
    $builddir = shift;
    $srcdir   = shift;
    $tmppfx   = shift;
}

use strict;
use warnings;

our ($builddir, $srcdir, $tmppfx);

for my $prog ("cmbuild", "cmsearch") {
    if (! -x "$builddir/src/$prog") { die "FAIL: didn't find $prog binary in $builddir/src\n"; }
}
my %aln = ();
for my $a ("Vault", "se", "Plant_SRP") {
    $aln{$a} = "$srcdir/testsuite/$a.sto";
    if (! -e $aln{$a}) { die "FAIL: didn't find $aln{$a}\n"; }
}
my $seqfile = "$srcdir/testsuite/1k.fa";
if (! -e $seqfile) { die "FAIL: didn't find $seqfile\n"; }

my @tmpfiles = ();
sub tmp { my $f = "$tmppfx.$_[0]"; push @tmpfiles, $f; unlink $f if -e $f; return $f; }
my $err   = tmp("err");
my $noev  = qr/^# WARNING: \S+: NO E-value statistics were written/;
my $esetw = qr/^# WARNING: E-value parameters that cmbuild predicts are less certain for --eset models/;

# build(): run cmbuild with <opts> on alignment <a>; return (cm file, output file)
sub build {
    my ($tag, $opts, $a) = @_;
    my ($cm, $out) = (tmp("$tag.cm"), tmp("$tag.out"));
    `$builddir/src/cmbuild --cpu 1 $opts -F $cm $aln{$a} > $out 2> $err`;
    if ($? != 0) { die "FAIL: cmbuild $opts on $a failed:\n" . slurp($err); }
    return ($cm, $out);
}

# 1.
my ($vdef, $vdef_out) = build("vdef", "", "Vault");
my ($v059)            = build("v059", "--ere 0.59", "Vault");
if (strip($v059) ne strip($vdef)) { die "FAIL: subtest 1: cmbuild --ere 0.59 on Vault differs from the default build\n"; }
if (nev($vdef) == 0)              { die "FAIL: subtest 1: default build of Vault has no ECM lines\n"; }
my ($sdef)  = build("sdef",  "",          "se");
my ($snone) = build("snone", "--enone",   "se");
my ($s03)   = build("s03",   "--ere 0.3", "se");
if (strip($snone) ne strip($sdef)) { die "FAIL: subtest 1: cmbuild --enone on se differs from the default build\n"; }
if (strip($s03)   ne strip($sdef)) { die "FAIL: subtest 1: cmbuild --ere 0.3 on se differs from the default build\n"; }

# 2.
my ($vset, $vset_out) = build("vset", "--eset 5", "Vault");
my $n = grep { $_ =~ $esetw } read_lines($vset_out);
if ($n != 1)          { die "FAIL: subtest 2: cmbuild --eset printed $n --eset WARNING lines, expected 1\n"; }
if (nev($vset) == 0)  { die "FAIL: subtest 2: cmbuild --eset wrote no ECM lines\n"; }
if (grep { $_ =~ $esetw } read_lines($vdef_out)) { die "FAIL: subtest 2: default build printed the --eset WARNING\n"; }

# 3.
my ($vunr, $vunr_out) = build("vunr", "--ere 2.0 --eforce", "Vault");
if (nev($vunr) != 0) { die "FAIL: subtest 3: unreachable --eforce build wrote ECM/NONULL3 lines\n"; }
$n = grep { $_ =~ $noev } read_lines($vunr_out);
if ($n != 1) { die "FAIL: subtest 3: unreachable --eforce build printed $n no-E-value WARNING lines, expected 1\n"; }

# 4.
my ($pdef, $pdef_out) = build("pdef", "--noss",          "Plant_SRP");
my ($pmod, $pmod_out) = build("pmod", "--noss --enone",  "Plant_SRP");
if (nev($pdef) == 0) { die "FAIL: subtest 4: default --noss build of Plant_SRP has no ECM lines\n"; }
if (grep { $_ =~ $noev } read_lines($pdef_out)) { die "FAIL: subtest 4: default --noss build printed the no-E-value WARNING\n"; }
if (nev($pmod) != 0) { die "FAIL: subtest 4: --noss --enone build of Plant_SRP wrote ECM/NONULL3 lines\n"; }
$n = grep { $_ =~ $noev } read_lines($pmod_out);
if ($n != 1) { die "FAIL: subtest 4: --noss --enone build printed $n no-E-value WARNING lines, expected 1\n"; }
my $sout = tmp("search.out");
`$builddir/src/cmsearch --cpu 1 $pmod $seqfile > $sout 2> $err`;
if ($? != 0) { die "FAIL: subtest 4: default cmsearch with the uncalibrated 0-bp CM failed:\n" . slurp($err); }
`$builddir/src/cmsearch --cpu 1 --nohmmonly $pmod $seqfile > $sout 2> $err`;
if ($? == 0) { die "FAIL: subtest 4: cmsearch --nohmmonly with the uncalibrated 0-bp CM succeeded\n"; }
if (slurp($err) !~ /cmcalibrate/) { die "FAIL: subtest 4: cmsearch --nohmmonly error doesn't mention cmcalibrate:\n" . slurp($err); }

foreach my $f (@tmpfiles) { unlink $f if -e $f; }
print "ok\n";
exit 0;

sub read_lines { my ($f) = @_; open(my $fh, "<", $f) || die "FAIL: couldn't open $f\n"; my @l = <$fh>; close $fh; return @l; }
sub slurp      { return join("", read_lines($_[0])); }
sub strip      { return join("", grep { $_ !~ /^(DATE|COM)\s/ } read_lines($_[0])); }
sub nev        { return scalar(grep { $_ =~ /^(ECM|NONULL3)/ } read_lines($_[0])); }
