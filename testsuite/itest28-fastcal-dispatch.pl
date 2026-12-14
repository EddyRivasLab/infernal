#! /usr/bin/perl

# Test how cmbuild chooses, or withholds, the CM E-value parameters it
# predicts (fastcal), from the model rather than the options:
#
# 1. Options that leave the model default-like give the default
#    build's CM file (apart from DATE and COM lines), E-value
#    parameters included: --ere 0.59 on Vault.sto (its default target),
#    and --enone and a below-floor --ere 0.3 on se.sto (3 sequences,
#    clen 24: default weighting already ends at eff seq # = nseq).
# 2. --eset prints a WARNING that predicted E-values are less accurate,
#    and per model a WARNING with --eset's ratio to the default eff seq #
#    and the accuracy measured in that ratio band, and still writes
#    E-value parameters; a default build prints neither WARNING.
# 3. --eforce at an unreachable --ere target (--ere 2.0 on Vault.sto)
#    writes no ECM or NONULL3 lines and prints a WARNING.
# 4. A 0-bp model with clen > 300 (Plant_SRP.sto with --noss, clen
#    305): the default build has E-value parameters; an entropy-
#    modified build (--enone) has none and prints a WARNING. cmsearch
#    searches it by default (HMM-only), and refuses --nohmmonly.
# 5. An entropy-modified build whose relative entropy is below the
#    default target (--eset 1 on Vault, about 0.2x its default eff seq
#    #) gets the default predictor, whose E-value parameters for this
#    model carry a fitted tailp; a raised one (--eset 20) gets the ere
#    predictor, which writes tailp 0.010000 (brief 26_0823-041).
# 6. --ere 2.0 with an --emaxseq cap the target is missed at: at 1e6
#    and 1000 (above 59.5x Vault's default eff seq # of 4.70, the range
#    E-value predictions were measured over) no ECM or NONULL3 lines and
#    a WARNING, like an unreachable --eforce; at 50 (11x) E-value
#    parameters and no such WARNING (brief 26_0823-041).
# 7. --eset outside the measured ratio range to the default eff seq #
#    (--eset 0.01 and --eset 2000 on Vault): no ECM or NONULL3 lines
#    and a WARNING; no per-model accuracy WARNING (brief 26_0823-041).
#
# Usage:    ./itest28-fastcal-dispatch.pl <builddir> <srcdir> <tmpfile prefix>
# Example:  ./itest28-fastcal-dispatch.pl ..         ..       tmpfoo
#
# EPN, Wed Nov 25 2026 (w/Claude)
# brief 26_0823-031; subtests 5-7 brief 26_0823-041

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
my $esetw = qr/^# WARNING: E-value parameters that cmbuild predicts are less accurate for --eset models/;
my $esetm = qr/^# WARNING: \S+: --eset \S+ is \S+x its default effective sequence number \(\S+\);/;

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
$n = grep { $_ =~ $esetm } read_lines($vset_out);
if ($n != 1)          { die "FAIL: subtest 2: cmbuild --eset printed $n per-model --eset WARNING lines, expected 1\n"; }
if (nev($vset) == 0)  { die "FAIL: subtest 2: cmbuild --eset wrote no ECM lines\n"; }
if (grep { $_ =~ $esetw || $_ =~ $esetm } read_lines($vdef_out)) { die "FAIL: subtest 2: default build printed an --eset WARNING\n"; }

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

# 5.
my ($vlow)  = build("vlow",  "--eset 1",  "Vault");
my ($vhigh) = build("vhigh", "--eset 20", "Vault");
if (nev($vlow) == 0 || nev($vhigh) == 0) { die "FAIL: subtest 5: an --eset build of Vault wrote no ECM lines\n"; }
if (grep { $_ =~ /^ECM\S*\s.*\s0\.010000\s*$/ } read_lines($vlow))  { die "FAIL: subtest 5: --eset 1 (lowered) build has tailp 0.010000: not the default predictor\n"; }
if (grep { $_ =~ /^ECM\S*\s.*\s0\.010000\s*$/ } read_lines($vhigh)) { } else { die "FAIL: subtest 5: --eset 20 (raised) build has no tailp 0.010000: not the ere predictor\n"; }

# 6.
for my $x ("1e6", "1000") {
    my ($vemx, $vemx_out) = build("vemx$x", "--ere 2.0 --emaxseq $x", "Vault");
    if (nev($vemx) != 0) { die "FAIL: subtest 6: --ere 2.0 --emaxseq $x build wrote ECM/NONULL3 lines\n"; }
    $n = grep { $_ =~ $noev } read_lines($vemx_out);
    if ($n != 1) { die "FAIL: subtest 6: --ere 2.0 --emaxseq $x build printed $n no-E-value WARNING lines, expected 1\n"; }
}
my ($vem50, $vem50_out) = build("vem50", "--ere 2.0 --emaxseq 50", "Vault");
if (nev($vem50) == 0) { die "FAIL: subtest 6: --ere 2.0 --emaxseq 50 build wrote no ECM lines\n"; }
if (grep { $_ =~ $noev } read_lines($vem50_out)) { die "FAIL: subtest 6: --ere 2.0 --emaxseq 50 build printed a no-E-value WARNING\n"; }

# 7.
for my $x ("0.01", "2000") {
    my ($vr, $vr_out) = build("vr$x", "--eset $x", "Vault");
    if (nev($vr) != 0) { die "FAIL: subtest 7: --eset $x build wrote ECM/NONULL3 lines\n"; }
    $n = grep { $_ =~ $noev } read_lines($vr_out);
    if ($n != 1) { die "FAIL: subtest 7: --eset $x build printed $n no-E-value WARNING lines, expected 1\n"; }
    if (grep { $_ =~ $esetm } read_lines($vr_out)) { die "FAIL: subtest 7: --eset $x build printed a per-model accuracy WARNING\n"; }
}

foreach my $f (@tmpfiles) { unlink $f if -e $f; }
print "ok\n";
exit 0;

sub read_lines { my ($f) = @_; open(my $fh, "<", $f) || die "FAIL: couldn't open $f\n"; my @l = <$fh>; close $fh; return @l; }
sub slurp      { return join("", read_lines($_[0])); }
sub strip      { return join("", grep { $_ !~ /^(DATE|COM)\s/ } read_lines($_[0])); }
sub nev        { return scalar(grep { $_ =~ /^(ECM|NONULL3)/ } read_lines($_[0])); }
