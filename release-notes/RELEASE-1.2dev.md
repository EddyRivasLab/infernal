# Infernal 1.2 release notes (in progress)

### Infernal 1.2 is under development; this file collects notable changes
### as they land on the development branch, ahead of an eventual release.

## Notable changes from 1.1.5:

 * **Infernal 1.2 reads only Infernal 1.2 model files: convert each
   Infernal 1.1 CM file once, with `cmconvert`, before using
   it.** Every program except `cmconvert` refuses a CM file written by
   Infernal 1.1 (format `INFERNAL1/a`) and says to convert it, as
   Infernal 1.1 did for Infernal 1.0 files. This includes the CM files
   of current Rfam releases.
   - `cmconvert old.cm > new.cm` writes the current format,
     `INFERNAL1/e` (see the next item). For a model built with
     `cmbuild --prior <f>`, add `--prior <f>`, or `--noprior` to
     convert it without that prior file. Converting takes seconds for
     most models and about a minute for the largest; all of Rfam takes
     a few CPU-minutes.
   - Converting leaves the CM's parameters and its `cmcalibrate`
     E-value parameters unchanged. It replaces only the filter HMM
     stored in the file with the profile HMMs Infernal 1.2 derives
     from the CM, so `cmsearch` and `cmscan` results can differ from
     Infernal 1.1's results on the original file. For most models,
     `cmalign` alignments are unchanged by the conversion. For some
     models, notably unstructured models built with `cmbuild --noh3pri`
     such as VADR's influenza models, bit scores and posterior
     probabilities can change slightly, and sequences that match the
     model poorly can align differently. This is because `cmalign`
     computes its alignment bands from the filter HMM, which
     `cmconvert` recomputes from the model.
   - Press `cmscan` databases again: a database pressed by Infernal
     1.1 is refused too. Convert its CM file, then run `cmpress -F` on
     the converted file.
   - To write a model that Infernal 1.1 can read, use
     `cmconvert --outfmt 1/a`. (In 1.1, as now, plain `cmconvert`
     writes the current format.)

 * The `cmsearch`/`cmscan` per-hit alignment display's base-pair-quality
   trailer line, previously labeled `NC`, is now labeled `PS` ("Pair
   Status") on every structured-CM hit, not just pseudoknot-containing
   ones. The line's existing negative-only nested-pair markup (`v`
   broken, `?` truncated half) is unchanged; pseudoknot pairs additionally
   get positive+negative pair-status marks (`=` maintained, `$` covarying,
   `x` broken). **Any user script that greps the human-readable alignment
   block for the ` NC` trailer will silently stop matching** — this is a
   plain-text/alidisplay-only change; machine-readable formats (`--tblout`,
   Stockholm output from `cmalign`) are unaffected.

 * **HMM-only search changes in `cmsearch` and `cmscan`.** These
   apply to `--hmmonly` and to models with no basepairs, which are
   searched in HMM-only mode by default.
   - The default HMM-only filter P-value thresholds are looser:
     `--hmmF1` 0.05 (was 0.02), `--hmmF2` 3e-3 (was 1e-3) and
     `--hmmF3` 1e-4 (was 1e-5), tuned for the HMM that 1.2 derives
     from the CM. HMM-only searches can report more hits, and take
     somewhat longer, than in 1.1.
   - `-g` combined with `--hmmonly`, which 1.1 rejected, now runs a
     glocal HMM-only search. With `-g` alone, models with no basepairs
     are now searched with a glocal HMM; in 1.1 `-g` switched them to
     a glocal CM search, which needed `cmcalibrate` E-value parameters.
     Use `--nohmmonly` for the 1.1 behavior.
   - New option `--hmmwindows`: with `--hmmonly` and `--noali`, stop
     after the third filter stage (Forward) and report the target
     windows that survive it instead of hits.

 * **`cmsearch` and `cmscan` no longer lose strong hits whose filter
   window was merged with neighboring windows and then rejected by the
   glocal Forward bias filter.** Windows that survive the local HMM
   filters are merged with overlapping or adjacent survivors before
   the glocal Forward stage, whose bias filter is computed over the
   whole merged window. A strong hit merged with long or
   compositionally biased neighbors could therefore be rejected,
   mostly on AT-rich sequence; for example, the 12S rRNA gene of the
   *Trypanoplasma borreli* kinetoplast maxicircle (GenBank OP278005.1)
   was missed with Rfam's RF02546 model. A merged window longer than
   2W that passes the glocal Forward filter with P <= 0.001 but fails
   its bias filter is now split into overlapping pieces of length 2W,
   which are scored on their own. Other windows are unaffected (github
   issue #99).
   - On a benchmark of 723 families searched against about 100 Mb,
     with filter thresholds for a 10 Mb database (`--FZ 10`), 7 more
     true hits are found (E-values from 4e-14 to 0.002) for about 4%
     more CPU time; with the default thresholds for 100 Mb, no true
     hits are gained and CPU time rises by about 1%. In these
     searches no hit found before was lost or changed score.
   - This also applies to glocal HMM-only searches (`--hmmonly -g`),
     where it can cost much more CPU time (about 2x in one test) when
     an AT-rich model is searched against AT-rich sequence.
   - The developer options `--F4bsplit <x>` (the glocal Forward
     P-value threshold for splitting, default 0.001) and `--noF4bsplit`
     (restores the previous behavior) control it, and `--verbose`
     reports how many windows were split.

 * **CMs can now store both a null3-on and a null3-off E-value
   parameter set ("store-both").** `cmcalibrate` fills the null3-on
   set, as before; `cmcalibrate --nonull3` fills the null3-off set and
   keeps an existing null3-on set, so a CM calibrated both ways gives
   `cmsearch --nonull3`/`cmscan --nonull3` E-values computed for that
   mode. `cmbuild` does not calibrate either set. A CM lacking the
   null3-off set falls back to the null3-on parameters for a
   `--nonull3` search, with a one-time warning.

 * **New CM file format `INFERNAL1/e`, written by `cmbuild`.** CM
   files no longer store a separately built filter HMM after each CM.
   The filter HMM is now the CM's maximum likelihood p7 HMM; it and
   the HMM used for HMM-only search (`--hmmonly`) are derived from the
   CM whenever the file is read, and the file stores only their
   E-value parameters. The format also adds the null3-off E-value
   parameters above and consensus pseudoknot annotation (`PKNOT`).
   The CM E-value lines are renamed `ECM_N3ON_LC`, `_GC`, `_LI` and
   `_GI` (Infernal 1.1's `ECMLC` etc.), and `ECM_N3OFF_LC` etc. for the
   null3-off set. The file records where each search mode's CM E-value
   parameters came from, on `EVSOURCE` lines (`cmcalibrate` and its
   settings, or `cmbuild`'s fast calibration); `cmconvert` records
   Infernal 1.1's `cmcalibrate` for a calibrated 1.1 model. A CM may
   carry E-value parameters for only some of the four search modes
   (local/glocal, CYK/Inside); `cmsearch` and `cmscan` then refuse a
   search that needs a missing mode, naming it, as they refuse an
   uncalibrated CM.
   Infernal 1.1 cannot read `INFERNAL1/e` files: it stops with a file
   format error rather than misreading them.

   Only `cmconvert` reads Infernal 1.1 (`INFERNAL1/a`) CM files (see
   the previous item); `cmconvert` converts them to
   `INFERNAL1/e`, deriving and calibrating the HMMs as `cmbuild`
   would. Infernal v1.0 CM files must still be converted with
   `cmconvert`, which now writes them in `INFERNAL1/e`. The `cmbuild` options
   `--p7ere`, `--p7eent`, `--p7prior`, `--p7hprior` and `--p7hemit`, which
   controlled how the separate filter HMM was built, have been
   removed; `--p7ml` is still accepted and has no effect.

 * **`cmcalibrate` no longer replaces existing E-value parameters
   unless told to.** If a CM already has E-value parameters in the
   modes a run would write, `cmcalibrate` stops before doing any work,
   says where the existing parameters came from (for an earlier
   `cmcalibrate` run, with its settings), and leaves the file
   unchanged. Give `--replace-cmcalibrate` to replace parameters from
   `cmcalibrate` (including those of a model converted from Infernal
   1.1), `--replace-fastcal` to replace those from `cmbuild`'s fast
   calibration, or both. **Pipelines that recalibrate models on
   purpose, such as rerunning `cmcalibrate` on a calibrated model,
   must add the option.**

 * **`cmalign` is faster with default settings, and its alignments
   stay close to 1.1.5's.** With default options, `cmalign` used
   1.9 to 2.8 times less CPU time than 1.1.5 on test sequences of
   657 Rfam families with CLEN below 1000, and 3.9 times less on
   held-out and seed SSU and LSU rRNA (CLEN 1000 to 4000). On held-out
   Rfam seed sequences, aligned whole and with known amounts cut from
   their ends, without the full-length bonus described below
   (`--trbonus 0`), 0.2% to 0.6% of alignments differ from 1.1.5's
   (2% to 5% for four rRNA models), and the fraction of residues
   aligned to their curated column is the same.
   Besides the changes below, the default tail loss probability for
   the HMM bands (`--tau`) is now 1e-6 (it was 1e-7). On that
   benchmark this cut CPU time by 20% to 23% below CLEN 1000, left
   rRNA alignment time about the same, and did not change accuracy.
   `cmsearch`, `cmscan` and `cmbuild --refine` keep their own `--tau`
   defaults.

 * **`cmalign` can align whole viral genomes with default settings.**
   In 1.1.5, aligning a SARS-CoV-2 genome (about 30 kb) to a model
   built from one needed about 28 Gb for the HMM band calculation
   alone, and was then refused at the default `--mxsize` after almost
   an hour; longer genomes crashed (github issue #74). In 1.2 a
   SARS-CoV-2 genome aligns to such a model in about 1 second using
   0.2 Gb (with the default HMM alignment for a model with no
   basepairs, below), or in 2 seconds using 0.4 Gb when aligned with
   the CM (`--nohmm`). The changes that make this possible:
   - For models with consensus length (CLEN) greater than 4000, the
     bands that constrain the alignment are derived from exact k-mer
     matches between each sequence and the model's consensus sequence,
     chained into a colinear set of anchors (`--p7band --p7kmerchain`).
     For the genome above, CM alignment with these bands was about 100
     times faster than with the plan 9 HMM bands used for smaller
     models, which `--hbanded` still selects.
   - `--mxsize` now also limits the memory of the plan 9 HMM band
     calculation, which is done in a checkpointed, lower-memory form
     when the full matrices do not fit. When the alignment matrices
     for a sequence do not fit, `cmalign` switches automatically, for
     that sequence only, to a checkpointed version of the optimal
     accuracy algorithm, and then to the divide-and-conquer CYK
     algorithm, before it stops with an error.
   - HMM alignment computes its Forward and Backward scores in double
     precision, and CM alignment rescales its scores during the
     calculation, so that single-precision rounding error no longer
     accumulates along very long sequences.

   The alignment method and bands used are reported in the `cmalign`
   output header.

 * **`cmalign` aligns models with no basepairs with their profile
   HMM** instead of the CM, which is faster and needs less memory. The
   new `--nohmm` option keeps such models on the CM. The new `--hmm`
   option selects HMM alignment for any model, and `--hmmvit` and
   `--hmmnoband` select its Viterbi alignment or its unbanded optimal
   accuracy alignment. By default HMM alignment uses
   Forward/Backward-derived (`--p7ibv`) bands for models of 4,000
   positions or fewer, and k-mer chain bands for longer ones. HMM
   alignment scores are HMM bit scores, and are not comparable to CM
   bit scores. HMM alignment has no local ends: sequence that does
   not match the model goes to insert states or to the unaligned
   ends, never to a `~` local-end column; the closest CM alignment is
   `-g` (`--nohmm -g` for a model with no basepairs).

 * **`cmalign` calls full-length sequences truncated less often.**
   Truncated alignment (the default) treated a full-length alignment
   as just one of all the possible fragments of the model, so it often
   called full-length sequences truncated. It now gives full-length
   alignments a 4-bit bonus when it decides whether a sequence is full
   length or truncated (5', 3' or both). On held-out Rfam seed
   sequences, the fraction of full-length sequences called truncated
   falls from about 14% to about 6%; the fraction of sequences missing
   1-5 nucleotides at an end that are called full length rises from
   about 6% to about 9%.
   - What changes in the output: the `trunc` label, the `cm from`/`cm
     to` span and the alignment of a sequence whose decision flips, and
     the `bit sc` of every alignment labeled `no` (not truncated) in
     truncated mode, which now includes the bonus on its full-length
     part (up to 4 bits higher than in 1.1, usually close to 4, even
     when the alignment is unchanged). Scores of alignments labeled
     5', 3' or 5'&3' are unchanged, and `--tfile` parse scores do not
     include the bonus.
   - The new `--trbonus <x>` option sets the bonus in bits;
     `--trbonus 0` restores 1.1's choice between full-length and
     truncated alignment. `--notrunc` is still the
     best choice for sequences known to be full length.
   - `cmbuild --refine` uses the same default bonus and has no option
     to change it (`cmbuild --notrunc` turns truncated alignment off).
     `cmsearch` and `cmscan` are unchanged, and so is HMM-only
     alignment (`cmalign --hmm`, the default for models with no base
     pairs).
   - This changes the truncated alignment model of Kolbe and Eddy
     (2009), in which every fragment, including full length, was
     equally likely a priori.

 * **`cmalign` stops with an error when a sequence has no valid
   truncated alignment within the HMM bands.** Earlier versions
   realigned such a sequence in non-truncated mode without saying so.
   The error names the sequence and the options that widen its bands
   (which depend on how the bands were made); `--notrunc`, which
   assumes the sequence is not truncated, may also let it align. The
   `failover` column of `--verbose` output, which marked such
   sequences, is removed.

 * **`cmalign` reports its memory use differently.** The header's
   `maximum aggregate DP matrix size` line, with `--mxsize`, is
   removed; `--mxsize` bounds the DP matrices per worker, but the
   model, a copy of it per worker, and the stored alignments come on
   top, so it was not a measure of total memory. The `mem (Mb)`
   column now reports the largest matrices that one step of a
   sequence's alignment needed; it used to add matrices that were
   never allocated. `--verbose` adds the columns `method` (the
   algorithm that aligned the sequence) and `bandretry` (band retries
   that ran).

 * **Models with no basepairs are now built the same way as models
   with basepairs**, with the same prior and entropy weighting target,
   instead of as if they were profile HMMs, so adding or removing a
   basepair no longer changes the rest of the model. Rebuilding a
   model that has no basepairs with 1.2 therefore changes its
   parameters and bit scores, and score thresholds set with an
   earlier version for such a model (such as Rfam-style gathering
   thresholds) may need to be re-checked. CM files built with earlier
   versions keep their parameters. `cmbuild --noh3pri`, which used to
   give this behavior, is still accepted and has no effect.

 * **The plan 9 HMM bands are calculated in floating point, which
   changes `cmalign` output, mostly toward better alignments.** For
   models with consensus length (CLEN) up to 4000, the bands that
   constrain CM alignment (and the final stage of `cmsearch` and
   `cmscan`) come from posterior probabilities computed by the plan 9
   HMM's Forward and Backward algorithms. These were computed in scaled
   integers, whose rounding made the Forward and Backward totals
   disagree by up to a few hundredths of a bit, so the posterior
   probabilities drifted along the model, and the estimated
   probability that a consensus position is used could exceed 1. They
   are now computed in floating point, and each sequence position's
   posterior probabilities are normalized to sum to 1. Three places
   where the Backward algorithm did not sum the same parses as the
   Forward algorithm are also fixed (two of them only in search).
   - In truncated alignment (the default), these probabilities decide
     which consensus positions are "likely used" by the alignment, and
     so which truncated alignment modes each part of the model may
     use. A position counts as likely used if its probability exceeds
     0.98, as in 1.1.
   - `cmsearch` and `cmscan` keep their thresholds. On a benchmark of
     723 families searched against about 100 Mb, they found the same
     true and false hits; some hit scores changed, almost all by less
     than 1 bit.
   - `cmalign --verbose` reports the `thresh1` and `thresh2` values
     that alignment used, with three decimals.
   - When the alignment matrices do not fit `--mxsize` even with the
     tightest bands, `cmalign` now uses the checkpointed alignment
     engine if it fits, instead of stopping with an error. Of 100 long
     rRNA-containing targets (5.6 to 12.7 kb), 92 align at the default
     `--mxsize`, each in at most about 2 minutes of CPU time.

 * **`cmalign` is about twice as fast for SSU and LSU rRNA and other
   models with base pairs and consensus length (CLEN) 1000 to 4000.**
   For these models the plan 9 HMM band calculation is now restricted
   to an envelope: for each sequence position, the model positions
   through which the plan 9 HMM's best alignment passing there scores
   within 20 bits of the best alignment (`--p7band --p7cp9env`). The
   envelope always contains the plan 9 HMM's Viterbi alignment.
   - On 2,190 held-out rRNA and other sequences of CLEN 1000 to 4000,
     alignment was 2.0 times faster than with `--hbanded` (median over
     families), and no score fell by more than 1 bit (one rose by more
     than 1 bit). On Rfam seed sequences of these models it was 2.3
     times faster, with no score more than 1 bit lower. Peak memory is
     lower for most sequences.
   - When the alignment matrices do not fit `--mxsize`, the bands are
     tightened as before, but not past tau 0.001 if the checkpointed
     alignment engine fits at that tau; that engine is then used.
   - The p7-banded plan 9 HMM Forward/Backward used by this method and
     by the k-mer chain bands (CLEN > 4000) rounded each log-sum table
     lookup down, which biased its probabilities slightly low and could
     widen the bands. Lookups are now rounded to nearest.
   - Alignment with `--notrunc` uses the envelope too. On full-length
     rRNA test sequences it gave the same alignments as the previous
     bands (within 0.3 bit), 1.6 to 3.1 times faster. `--notrunc`
     assumes full-length input; for fragments use the default
     truncated alignment.
   - `--hbanded` selects the previous bands. Bands for models below
     CLEN 1000 and with no base pairs are not affected by this change;
     above CLEN 4000 only the
     rounding change above applies. The output header names the band
     method.

 * **New `cmalign` band options.** `--p7band` derives the bands for CM
   alignment from the model's profile HMM instead of its plan 9 HMM;
   `--p7ibv` (bands from Forward/Backward, with `--p7ibv-mem` for a
   low-memory version), `--p7kmerchain` (k-mer chain bands) and
   `--p7cp9env` (plan 9 HMM bands in an envelope) choose how. They also apply to HMM alignment (`--hmm`). See the `cmalign`
   man page.

 * **`cmalign --sub` and `cmbuild --refine --sub` have been removed.**
   `--sub` aligned each sequence to a sub-CM covering the consensus
   columns that an HMM predicted for its first and last residues. It
   was an older method for partial sequences than truncated alignment,
   which has been the default since 1.1 and handles partial sequences
   as accurately, much faster and in far less memory (`--sub` could
   need about 28 GB for one 30 kb viral genome). For the glocal
   equivalent of `-g --sub --notrunc`, use `-g` without `--notrunc`.
   Command lines that pass `--sub` now fail with an unknown-option
   error.

## Bug fixes:

 * fixes `cmalign` crashing (segmentation fault, no error message)
   when (sequence length + 1) x (model CLEN + 1) exceeds 2^31, for
   example when aligning a genome to a genome-length model of more
   than about 46 kb (github issue #74).

 * fixes truncated alignment silently failing for models with a CLEN
   of 46,341 or more, because of an integer overflow (github issue
   #59).

 * fixes `cmalign`'s HMM-banded Outside algorithm writing local-end
   (EL) matrix cells outside their valid range, which changed some
   local alignments (github issue #64).

 * fixes `cmalign` silently aligning a 5'- or 3'-truncated sequence to
   a single consensus position (or none), hundreds of bits below its
   real score, when the HMM bands had been tightened to fit
   `--mxsize` (github issue #87).

 * fixes `cmalign --nonbanded` crashing on a NaN score in truncated
   alignment (github issue #52).

 * fixes `cmalign --mapali` corrupting rows of the included alignment
   that begin with `~` (github issue #61).

 * fixes `cmbuild -O` intermittently writing one row of the resaved
   alignment truncated and filled with stray bytes (github issue #66).

 * fixes `cmbuild --eset 0` writing models that could not be read,
   for alignments with no basepairs and for `--p7ml` builds (github
   issue #57).

 * fixes `cmbuild` aborting with "xl,xr do not bracket a root" during
   entropy weighting for some alignments (github issue #71).

 * fixes the `bias` column of HMM-only `cmsearch` and `cmscan` hits
   being reported in nats instead of bits (github issue #55).

 * fixes `cmsearch` and `cmscan` `--incT` working only when `-T` was
   also used (github issue #40).

 * fixes a `cmbuild --refine` bug related to fragments (github issue
   #42).

 * fixes `cmalign --mpi` workers quitting early when they were given
   no sequence, for example when there were fewer sequences than
   workers. Open MPI then printed "unexpected tag-receive descriptor
   ... not matched" warnings to standard output, and in rare cases the
   run could hang. Alignments were not affected.

 * fixes `--mpi` runs of `cmsearch`, `cmscan`, `cmcalibrate` and
   `cmalign` printing stray bytes after an error message raised by a
   worker (for example "You may need to run cmcalibrate." followed by
   garbage characters), because the message was sent without its
   terminating NUL. A worker's error message longer than 511
   characters also made the worker read past the end of its message
   buffer.

 * fixes `cmsearch` and `cmalign` silently mishandling a sequence that
   contains a letter outside the RNA/DNA alphabet (e.g. `J`).
   `cmsearch` dropped the letter, so every hit coordinate after it was
   off by one per dropped letter; `cmalign` dropped it but still
   counted it, so the aligned sequence ended with residues read from
   past its end. Both now stop with an "illegal character" error, as
   `cmscan` already did (github issue #100). Both programs now read
   sequence files in digital mode, which newer Easel versions require.

 * sequences and alignments containing `*` (the nonresidue symbol,
   which is not a valid RNA or DNA character) are now refused, with an
   error naming the sequence or alignment row and the position of the
   first `*`, by `cmalign` (including `--mapali`), `cmbuild`,
   `cmsearch`, `cmscan` and `cmcalibrate --gc`. 1.1.5 aligned some
   such sequences, crashed (segmentation fault) or returned
   suboptimal alignments on others, built models from such
   alignments, and `cmsearch` and `cmscan` silently missed hits that
   contained a `*` (github issue #111).

 * consensus structure lines now annotate single-stranded positions
   between top-level stems as `:` (full WUSS notation) instead of `-`
   or `,` (github issue #69).

Infernal 1.2 is not yet released; this notes file will be finalized at
release time.
