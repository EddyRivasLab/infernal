/* cmbuild: covariance model construction from a multiple sequence alignment.
 *
 * SRE, Thu Jul 27 13:19:43 2000 [StL]
 */

#include <esl_config.h>
#include <p7_config.h>
#include "config.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_distance.h"
#include "esl_dmatrix.h"
#include "esl_getopts.h"
#include "esl_msa.h"
#include "esl_msafile.h"
#include "esl_msaweight.h"
#include "esl_msacluster.h"
#include "esl_stack.h"
#include "esl_stopwatch.h"
#ifdef HMMER_THREADS
#include "esl_threads.h"
#endif
#include "esl_tree.h"
#include "esl_vectorops.h"
#include "esl_wuss.h"

#include "hmmer.h"

#include "infernal.h"
#include "cm_fast_calibrate.h"

#ifdef HMMER_THREADS
#define CPUOPTS     NULL
#endif

#define CONOPTS "--fast,--hand,--rsearch"                      /* Exclusive options for model construction                    */
#define WGTOPTS "--wpb,--wgsc,--wblosum,--wnone,--wgiven"      /* Exclusive options for relative weighting                    */
#define EFFOPTS "--eent,--enone,--eset"                        /* Exclusive options for effective sequence number calculation */
#define FRAGOPTS "--fragthresh,--fragnrfpos,--fraggiven"       /* Exclusive options for fragment definition                   */
#define CLUSTOPTS "--ctarget,--cmaxid,--call,--corig,--cdump"  /* options for clustering the input aln and building a CM from each cluster */

static ESL_OPTIONS options[] = {
  /* name           type      default  env  range     toggles      reqs       incomp  help  docgroup*/
  { "-h",        eslARG_NONE,   FALSE, NULL, NULL,      NULL,      NULL,        NULL, "show brief help and exit",                                 1 },
  { "--version", eslARG_NONE,   FALSE, NULL, NULL,      NULL,      NULL,        NULL, "show version info and exit",                               1 },
  { "-n",        eslARG_STRING, NULL,  NULL, NULL,      NULL,      NULL,        NULL, "name the CM(s) <s>, (only if single aln in file)",         1 },
  { "-F",        eslARG_NONE,   FALSE, NULL, NULL,      NULL,      NULL,        NULL, "force; allow overwriting of <cmfile_out>",                 1 },
  { "-o",        eslARG_OUTFILE,FALSE, NULL, NULL,      NULL,      NULL,        NULL, "direct summary output to file <f>, not stdout",            1 },
  { "-O",        eslARG_OUTFILE,FALSE, NULL, NULL,      NULL,      NULL,        NULL, "resave consensus/insert column annotated MSA to file <f>", 1 },
  { "--devhelp", eslARG_NONE,   NULL,  NULL, NULL,      NULL,      NULL,        NULL, "show list of otherwise hidden developer/expert options",   1 },
#ifdef HMMER_THREADS
  { "--cpu",     eslARG_INT, CMNCPU,"INFERNAL_NCPU","n>=0",  NULL,      NULL,   CPUOPTS, "number of parallel CPU workers to use for multithreads",   1 },
#endif

  /* Expert model construction options */
  /* name          type            default  env  range       toggles       reqs        incomp  help  docgroup*/
  { "--fast",      eslARG_NONE,"default",   NULL, NULL,      CONOPTS,      NULL,         NULL, "assign cols w/ >= symfrac residues as consensus",                2 },
  { "--hand",      eslARG_NONE,    FALSE,   NULL, NULL,      CONOPTS,      NULL,         NULL, "use reference coordinate annotation to specify consensus",       2 },
  { "--symfrac",   eslARG_REAL,    "0.5",   NULL, "0<=x<=1",    NULL,      NULL,         NULL, "fraction of non-gaps to require in a consensus column [0..1]",   2 },
  { "--fragthresh",eslARG_REAL,    "0.5",   NULL, "0<=x<=1",FRAGOPTS,      NULL,         NULL, "if aligned seq spans <= x*alen, tag seq as a fragment",          2 },
  { "--fragnrfpos", eslARG_INT,    NULL,    NULL, "n>=0",   FRAGOPTS,  "--hand",         NULL, "w/--hand, seqs w/ > <n> 5' or 3' consensus gaps are fragments",  2 },
  { "--fraggiven", eslARG_NONE,    FALSE,   NULL,  NULL,    FRAGOPTS,      NULL,         NULL, "use fragment info, if any, in input MSA, don't infer frags",     2 },
  { "--noss",      eslARG_NONE,    FALSE,   NULL,  NULL,        NULL,      NULL,         NULL, "ignore secondary structure annotation in input alignment",       2 },
  { "--sscons",    eslARG_STRING,   NULL,   NULL,  NULL,        NULL,      NULL,     "--noss", "build consensus structure from #=GC <s>, not SS_cons",           2 },
  { "--rsearch", eslARG_INFILE,     NULL,    NULL, NULL,     CONOPTS,      NULL,      "--p56", "use RSEARCH parameterization with RIBOSUM matrix file <f>",      2 }, 
  { "--consrf",    eslARG_NONE,    FALSE,   NULL, NULL,         NULL,  "--hand",         NULL, "with --hand, rewrite RF line with consensus sequence",           2 },

  /* Other model construction options */
  /* name          type            default  env  range       toggles       reqs        incomp  help  docgroup*/
  { "--null",      eslARG_INFILE,  NULL,    NULL, NULL,         NULL,      NULL,  "--rsearch", "read null (random sequence) model from file <f>",                3 },
  { "--prior",     eslARG_INFILE,  NULL,    NULL, NULL,         NULL,      NULL,  "--rsearch", "read priors from file <f>",                                      3 },
  /* below are only shown with --devhelp */
  { "--betaW",     eslARG_REAL,    "1E-7",  NULL, "x>1E-18",    NULL,      NULL,         NULL, "set tail loss prob for calc'ing W (max size of a hit) to <x>", 103 },
  { "--beta1",     eslARG_REAL,    "1E-7",  NULL, "x>1E-18",    NULL,      NULL,         NULL, "set tail loss prob for calc'ing tighter set of QDBs to <x>",   103 },
  { "--beta2",     eslARG_REAL,    "1E-15", NULL, "x>1E-18",    NULL,      NULL,         NULL, "set tail loss prob for calc'ing looser  set of QDBs to <x>",   103 },
  { "--informat",  eslARG_STRING,  NULL,    NULL, NULL,         NULL,      NULL,         NULL, "specify input alignment is in format <s> (Stockholm or Pfam)", 103 },
  { "--v1p0",      eslARG_NONE,    FALSE,   NULL, NULL,         NULL,      NULL,         "--ere",  "parameterize CM using methods from Infernal v1.0.2",          103 },
  { "--p56",       eslARG_NONE,    NULL,    NULL, NULL,         NULL,      NULL,    "--prior", "use the default prior from Infernal v0.56 through v1.0.2",     103 },
  { "--noh3pri",   eslARG_NONE,    NULL,    NULL, NULL,         NULL,      NULL,         NULL, "no effect: 0 basepair models always use the default prior",    103 },
  { "--iins",      eslARG_NONE,    FALSE,   NULL, NULL,         NULL,      NULL,         NULL, "allow informative insert emissions, do not zero them",         103 },
  { "--iflank",    eslARG_NONE,    FALSE,   NULL, NULL,         NULL,      NULL,         NULL, "learn ROOT_IL/ROOT_IR transitions for 5'/3' flanking residues",103 },
  { "--nobalance", eslARG_NONE,    FALSE,   NULL, NULL,         NULL,      NULL,         NULL, "don't rebalance the CM; number in strict preorder",            103 },
  { "--nodetach",  eslARG_NONE,    FALSE,   NULL, NULL,         NULL,      NULL,         NULL, "do not 'detach' one of two inserts that model same column",    103 },
  { "--elself",    eslARG_REAL,    "0.94",  NULL, "0<=x<=1",    NULL,      NULL,         NULL, "set EL self transition prob to <x>",                           103 },
  { "--n2omega",   eslARG_REAL,    "0.000015258791",NULL,"x>0", NULL,      NULL,         NULL, "set prior probability of null2 model as <x>",                  103 }, 
  { "--n3omega",   eslARG_REAL,    "0.000015258791",NULL,"x>0", NULL,      NULL,         NULL, "set prior probability of null3 model as <x>",                  103 }, 

  /* Alternate relative sequence weighting strategies */
  /* name        type         default   env  range     toggles         reqs  incomp  help  docgroup*/
  { "--wpb",     eslARG_NONE,"default", NULL, NULL,    WGTOPTS,        NULL, NULL, "Henikoff position-based weights",                   4 },
  { "--wgsc",    eslARG_NONE,     NULL, NULL, NULL,    WGTOPTS,        NULL, NULL, "Gerstein/Sonnhammer/Chothia tree weights",          4 },
  { "--wnone",   eslARG_NONE,     NULL, NULL, NULL,    WGTOPTS,        NULL, NULL, "don't do any relative weighting; set all to 1",     4 },
  { "--wgiven",  eslARG_NONE,     NULL, NULL, NULL,    WGTOPTS,        NULL, NULL, "use weights as given in MSA file",                  4 },
  { "--wblosum", eslARG_NONE,     NULL, NULL, NULL,    WGTOPTS,        NULL, NULL, "Henikoff simple filter weights",                    4 },
  { "--wid",     eslARG_REAL,   "0.62", NULL,"0<=x<=1",   NULL, "--wblosum", NULL, "for --wblosum: set identity cutoff",                4 },

  /* Alternate effective sequence weighting strategies */
  /* name        type            default    env     range toggles      reqs   incomp  help  docgroup*/
  { "--eent",    eslARG_NONE, "default",    NULL,   NULL, EFFOPTS,     NULL,   NULL, "(CM) adjust eff seq # to achieve relative entropy target",      5 },
  { "--enone",   eslARG_NONE,     FALSE,    NULL,   NULL, EFFOPTS,     NULL,   NULL, "(CM) no effective seq # weighting: just use nseq",              5 },
  { "--ere",     eslARG_REAL,      NULL,    NULL,  "x>0",    NULL, "--eent",   NULL, "(CM) for --eent: set target relative entropy to <x>",           5 },
  { "--eset",    eslARG_REAL,      NULL,    NULL, "x>=0", EFFOPTS,     NULL,   NULL, "(CM) set eff seq # for all models to <x>",                      5 },
  { "--eminseq", eslARG_REAL,     "0.1",    NULL, "x>=0",    NULL, "--eent",   NULL, "for --eent: set minimum effective sequence number to <x>",      5 },
  { "--emaxseq", eslARG_REAL,      NULL,    NULL, "x>=0",    NULL, "--eent",   NULL, "for --eent: set maximum effective sequence number to <x>",      5 },
  { "--eforce",  eslARG_NONE,     FALSE,    NULL,   NULL,    NULL,  "--ere","--emaxseq", "for --ere: let eff seq # exceed nseq to reach the target",       5 },
  { "--ehmmre",  eslARG_REAL,      NULL,    NULL,  "x>0",    NULL, "--eent",   NULL, "for --eent: set minimum HMM relative entropy to <x>",           5 }, 
  { "--esigma",  eslARG_REAL,    "45.0",    NULL,  "x>0",    NULL, "--eent",   NULL, "for --eent: set sigma param to <x>",                            5 },

  /* Filter p7 HMM construction: the filter HMM is always the CM's ML p7
   * HMM, derived from the CM (brief 26_0821-162). --p7ml is accepted,
   * as a no-op, for existing scripts; the options that configured the
   * separately built filter HMM (--p7eent, --p7ere, --p7prior,
   * --p7hprior, --p7hemit) were removed with it. */
  /* name         type           default  env  range toggles  reqs  incomp    help  docgroup*/
  { "--p7ml",     eslARG_NONE,    FALSE, NULL, NULL, NULL,    NULL,     NULL, "no effect: the filter p7 HMM is always the ML p7 HMM",         106 },

  /* Options controlling filter p7 HMM calibration */
  /* name        type         default  env   range toggles   reqs  incomp       help  docgroup*/
  { "--EmN",     eslARG_INT,    "200", NULL, "n>0",   NULL,  NULL, NULL,        "number of sampled seqs to use for p7 local MSV calibration",    7 },
  { "--EvN",     eslARG_INT,    "200", NULL, "n>0",   NULL,  NULL, NULL,        "number of sampled seqs to use for p7 local Vit calibration",    7 },
  { "--ElfN",    eslARG_INT,    "200", NULL, "n>0",   NULL,  NULL, NULL,        "number of sampled seqs to use for p7 local Fwd calibration",    7 },
  { "--EgfN",    eslARG_INT,     NULL, NULL, "n>0",   NULL,  NULL, NULL,        "number of sampled seqs for p7 glocal Fwd calibration [48; 8 if clen>=4000]", 7 },
  { "--Esim",    eslARG_NONE,   FALSE, NULL, NULL,    NULL,  NULL, NULL,        "simulate glocal Fwd stats (N=5000, fit top 5%), don't predict; slower", 7 },
  /* below are only shown with --devhelp */
  { "--Elftp",   eslARG_REAL, "0.055", NULL, "x>0.",  NULL,  NULL, NULL,        "fit p7 local fwd exp tail to <f> fraction of scoring dist",   107 },
  { "--Egftp",   eslARG_REAL, "0.065", NULL, "x>0.",  NULL,  NULL, NULL,        "fit p7 glocal fwd exp tail to <f> fraction of scoring dist",  107 },
  { "--Ereal",   eslARG_NONE,   FALSE, NULL, NULL,    NULL,  NULL, NULL,        "sample realistic, not iid genomic seqs, for p7 calibration",  107 },
  { "--Enull3",  eslARG_NONE,   FALSE, NULL, NULL,    NULL,  NULL, NULL,        "use null3 correction in p7 calibrations",                     107 },
  { "--Ebias",   eslARG_NONE,   FALSE, NULL, NULL,    NULL,  NULL, NULL,        "use bias correction in p7 calibrations",                      107 },
  { "--Ebig",    eslARG_NONE,   FALSE, NULL, NULL,    NULL,  NULL, NULL,        "calibrate HMMs with 10000 samples and a 0.01 tail (slower)",  107 },
  { "--Elcmult", eslARG_REAL,   "2.0", NULL, "x>0.",  NULL,  NULL, NULL,        "length of seqs to search for local stats is <x> * cm->clen",  107 },
  { "--Egcmult", eslARG_REAL,   "2.0", NULL, "x>0.",  NULL,  NULL, NULL,        "length of seqs to search for glocal stats is <x> * cm->clen", 107 },
  { "--ElL",     eslARG_INT,     NULL, NULL, "n>0",   NULL,  NULL, "--Elcmult", "length of seqs to search for local stats is <n>",             107 },
  { "--EgL",     eslARG_INT,     NULL, NULL, "n>0",   NULL,  NULL, "--Egcmult", "length of seqs to search for glocal stats is <n>",            107 },
  { "--Eseed",   eslARG_INT,     "42", NULL, "n>=0",  NULL,  NULL, NULL,        "set RNG seed for p7 calibration to <n> (0=arbitrary)",         107 },
  { "--p7pad",      eslARG_NONE,    FALSE, NULL, NULL,    NULL,  NULL, "--no-p7pad", "compute p7 per-node band pads (O(M^2) memory)",               107 },
  { "--no-p7pad",   eslARG_NONE,    FALSE, NULL, NULL,    NULL,  NULL, "--p7pad",    "don't compute p7 per-node band pads (the default)",           107 },
  { "--p7pad-N",    eslARG_INT,    "1000", NULL, "n>0",   NULL,  "--p7pad", NULL,   "number of parsetree samples for p7 pad simulation",            107 },
  { "--p7pad-q",    eslARG_REAL,   "0.99", NULL, "0<x<=1",NULL,  "--p7pad", NULL,   "quantile for p7 pad per-node deficit distribution",             107 },
  { "--p7pad-seed", eslARG_INT,      "42", NULL, "n>=0",  NULL,  "--p7pad", NULL,   "set RNG seed for p7 pad simulation (0=arbitrary)",              107 },
  { "--p7pad-cpu",  eslARG_INT,    CMNCPU, NULL, "n>=0",  NULL,  "--p7pad", NULL,   "number of parallel CPUs for p7 pad simulation (0=serial)",    107 },
  /* LocalMu mini-simulation options */
  { "--localmu-N",        eslARG_INT,     NULL,  NULL, "n>0",     NULL, "--localmu", "--no-localmu",  "number of seqs for local-mu mini-sim (default auto by clen)",        107 },
  { "--localmu-seed",     eslARG_INT,     "42",  NULL, "n>=0",    NULL, "--localmu", "--no-localmu",  "RNG seed for local-mu mini-simulation (0=arbitrary)",                107 },
  { "--localmu-nowcap",   eslARG_NONE,   FALSE,  NULL, NULL,      NULL, "--localmu", "--no-localmu",  "disable W-cap in local-mu mini-simulation",                          107 },
  { "--localmu-lc-lambda",eslARG_REAL,    NULL,  NULL, "x>0.0",   NULL, "--localmu", "--no-localmu",  "override regression lambda for EXP_CM_LC (diagnostic)", 107 },
  { "--localmu-li-lambda",eslARG_REAL,    NULL,  NULL, "x>0.0",   NULL, "--localmu", "--no-localmu",  "override regression lambda for EXP_CM_LI (diagnostic)", 107 },
  { "--localmu-L",        eslARG_INT,     NULL,  NULL, "n>0",     NULL, "--localmu", "--no-localmu",  "override per-seq length L (default 2*W_eff; e.g. 10000 for cmcal-like)", 107 },
  { "--localmu-beta",     eslARG_REAL,    NULL,  NULL, "x>0.0",   NULL, "--localmu", "--no-localmu",  "QDB beta for local-mu mini-sim (default 1e-15, cmcal default)",        107 },
  { "--localmu-score-dump",eslARG_OUTFILE,NULL,  NULL, NULL,      NULL, "--localmu", "--no-localmu",  "dump all CYK/Inside hit scores to <f> (TSV: mode\\tscore)",            107 },
  { "--localmu-K-from-sim",eslARG_NONE,  FALSE,  NULL, NULL,      NULL, "--localmu", "--no-localmu",  "replace regression nrandhits with sim-derived K for ECMLC/ECMLI",   107 },
  { "--localmu",          eslARG_NONE,   FALSE,  NULL, NULL,      NULL,  NULL,    "--no-localmu",  "enable cm_LocalMu mini-sim (ship default: OFF, ridge-only)", 107 },
  { "--no-localmu",       eslARG_NONE,   FALSE,  NULL, NULL,      NULL,  NULL,         NULL,    "explicit form of ship default (mini-sim OFF; retained for compat)", 107 },
  { "--smallcm-lambda",   eslARG_REAL,    NULL,  NULL, NULL,      NULL,  NULL,         NULL,    "constant local-mode lambda for clen<clenmax (ship 0.62; <=0 disables)", 107 },
  { "--smallcm-clenmax",  eslARG_INT,     "60",  NULL, "n>0",     NULL,  NULL,         NULL,    "clen threshold for small-CM lambda override / --localmu-smallonly", 107 },
  { "--localmu-smallonly",eslARG_NONE,   FALSE,  NULL, NULL,      NULL, "--localmu", "--no-localmu",  "run local-mu mini-sim only for clen<clenmax (ridge for big CMs)", 107 },
  { "--localmu-fitlambda",eslARG_NONE,   FALSE,  NULL, NULL,      NULL, "--localmu", "--no-localmu",  "refit lambda jointly with mu in local-mu mini-sim", 107 },

  /* Refining the input alignment */
  /* name          type            default  env  range    toggles      reqs         incomp  help  docgroup*/
  { "--refine",    eslARG_OUTFILE,   NULL, NULL, NULL,    NULL,       NULL,           NULL, "refine input aln w/Expectation-Maximization, save to <f>",          8 },
  { "-l",          eslARG_NONE,     FALSE, NULL, NULL,    NULL, "--refine",           NULL, "w/--refine, configure model for local alignment [default: global]", 8 },
  { "--gibbs",     eslARG_NONE,     FALSE, NULL, NULL,    NULL, "--refine",           NULL, "w/--refine, use Gibbs sampling instead of EM",                      8 },
  { "--seed",      eslARG_INT,        "0", NULL, "n>=0",  NULL,  "--gibbs",           NULL, "w/--gibbs, set RNG seed to <n> (if 0: one-time arbitrary seed)",    8 },
  { "--cyk",       eslARG_NONE,     FALSE, NULL, NULL,    NULL, "--refine",           NULL, "w/--refine, use CYK instead of optimal accuracy",                   8 },
  { "--notrunc",   eslARG_NONE,     FALSE, NULL, NULL,    NULL, "--refine",           NULL, "w/--refine, do not use truncated alignment algorithm",              8 },
  { "--miss",      eslARG_NONE,     FALSE, NULL, NULL,    NULL, "--refine",           NULL, "w/--refine, mark seqs w/terminal gaps as fragments",                8 },
  /* below are only shown with --devhelp */
  { "--nonbanded", eslARG_NONE,     FALSE, NULL, NULL,    NULL, "--refine",           NULL, "do not use bands to accelerate alignment with --refine",          108 },
  { "--indi",      eslARG_NONE,     FALSE, NULL, NULL,    NULL, "--refine",           NULL, "print individual sequence scores during MSA refinement",          108 },
  { "--fins",      eslARG_NONE,     FALSE, NULL, NULL,    NULL, "--refine",           NULL, "w/--refine, flush inserts left/right in alignments",              108 },
  { "--tau",       eslARG_REAL,    "1E-7", NULL, "0<x<1", NULL, "--refine",  "--nonbanded", "set tail loss prob for HMM bands to <x>",                         108 },
  { "--mxsize",    eslARG_REAL,  "2048.0", NULL, "x>0.",  NULL, "--refine",           NULL, "set maximum allowable DP matrix size to <x> Mb",                  108 },
  { "--rdump",     eslARG_OUTFILE  , NULL, NULL, NULL,    NULL, "--refine",           NULL, "w/--refine, print all intermediate alignments to <f>",            108 },

  /* All options below are developer options, only shown if --devhelp invoked */
  /* Developer verbose output options */
  /* name           type          default  env   range toggles reqs  incomp help  docgroup*/
  { "--verbose",    eslARG_NONE,    FALSE, NULL, NULL,   NULL, NULL, NULL,  "be verbose with output",                                      109 },
  { "--cfile",      eslARG_OUTFILE,  NULL, NULL, NULL,   NULL, NULL, NULL,  "save count vectors to file <f>",                              109 },
  { "--efile",      eslARG_OUTFILE,  NULL, NULL, NULL,   NULL, NULL, NULL,  "save emission score information to file <f>",                 109 },
  { "--tfile",      eslARG_OUTFILE,  NULL, NULL, NULL,   NULL, NULL, NULL,  "dump individual sequence parsetrees to file <f>",             109 },
  { "--cmtbl",      eslARG_OUTFILE,  NULL, NULL, NULL,   NULL, NULL, NULL,  "save tabular description of CM topology to file <f>",         109 },
  { "--emap",       eslARG_OUTFILE,  NULL, NULL, NULL,   NULL, NULL, NULL,  "save consensus emit map to file <f>",                         109 },
  { "--gtree",      eslARG_OUTFILE,  NULL, NULL, NULL,   NULL, NULL, NULL,  "save tree description of master tree to file <f>",            109 },
  { "--gtbl",       eslARG_OUTFILE,  NULL, NULL, NULL,   NULL, NULL, NULL,  "save tabular description of master tree to file <f>",         109 },
  { "--occfile",    eslARG_OUTFILE,  NULL, NULL, NULL,   NULL, NULL, NULL,  "save expected occupancy of each CM state to <f>",             109 },
  { "--cp9occfile", eslARG_OUTFILE,  NULL, NULL, NULL,   NULL, NULL, NULL,  "save expected occupancy of each CP9 ML HMM state to <f>",     109 },
  { "--fp7occfile", eslARG_OUTFILE,  NULL, NULL, NULL,   NULL, NULL, NULL,  "save expected occupancy of each filter P7 HMM state to <f>",  109 },

  /* Building multiple CMs after clustering input MSA */
  /* name        type            default env   range      toggles reqs  incomp    help  docgroup*/
  { "--ctarget", eslARG_INT,     NULL,   NULL, "n>0" ,    NULL,   NULL, "--call", "build (at most) <n> CMs by partitioning MSA into <n> clusters", 110 },
  { "--cmaxid",  eslARG_REAL,    NULL,   NULL, "0.<x<1.", NULL,   NULL, "--call", "max fractional id b/t 2 clusters is <x>, each cluster -> CM",   110 }, 
  { "--call",    eslARG_NONE,    FALSE,  NULL, NULL,      NULL,   NULL,     NULL, "build a separate CM from every seq in MSA",                     110 },
  { "--corig",   eslARG_NONE,    FALSE,  NULL, NULL,      NULL,   NULL,     NULL, "build an additional CM from the original, full MSA",            110 }, 
  { "--cdump",   eslARG_OUTFILE, NULL,   NULL, NULL,      NULL,   NULL,     NULL, "dump the MSA for each cluster (CM) to file <f>",                110 },

  /* Developer options related to experimental local begin/end modes */
  /* name        type          default env   range      toggles reqs  incomp       help  docgroup*/
  { "--pbegin",  eslARG_REAL,  "0.05", NULL, "0<x<1",   NULL,   NULL,  NULL,       "set aggregate local begin prob to <x>", 111 },
  { "--pend",    eslARG_REAL,  "0.05", NULL, "0<x<1",   NULL,   NULL,  NULL,       "set aggregate local end prob to <x>",   111 },
  { "--pebegin", eslARG_NONE,   FALSE, NULL, NULL,      NULL,   NULL,  "--pbegin", "set all local begins as equiprobable",  111 },
  { "--pfend",   eslARG_REAL,   NULL,  NULL, "0<x<1",   NULL,   NULL,  "--pend",   "set all local end probs to <x>",        111 },

  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};

/* struct cfg_s : "Global" application configuration shared by all threads/processes
 * 
 * This structure is passed to routines within main.c, as a means of semi-encapsulation
 * of shared data among different parallel processes (threads or MPI processes).
 * This strategy is used despite the fact that a MPI version of cmbuild does not
 * yet exist! 
 */
struct cfg_s {
  FILE         *ofp;		/* output file (default is stdout) */

  char         *alifile;	/* name of the alignment file we're building CMs from  */
  int           fmt;		/* format code for alifile */
  ESL_MSAFILE  *afp;            /* open alifile  */
  ESL_ALPHABET *abc;		/* digital alphabet */

  char         *cmfile;         /* file to write CM to                    */
  FILE         *cmoutfp;        /* CM output file handle                  */

  char         *postmsafile;	/* optional file to resave annotated MSAs to  */
  FILE         *postmsafp;	/* open <postmsafile>, or NULL */

  float        *null;		/* null model                              */
  Prior_t      *pri;		/* mixture Dirichlet prior for the CM     */

  fullmat_t    *fullmat;        /* if --rsearch, the full RIBOSUM matrix */

  int           be_verbose;	/* standard verbose output, as opposed to one-line-per-CM summary */
  int           nali;		/* which # alignment this is in file */
  int           nnamed;		/* number of alignments that had their own names */
  int           ncm_total;      /* which # CM this is that we're constructing (we may build > 1 per file) */
  ESL_RANDOMNESS *r;            /* source of randomness, only created if --gibbs enabled */
  
  /* optional files used for building additional filter p7 HMMs */

  /* optional output files */
  FILE         *cfp;            /* for --cfile */
  FILE         *escfp;          /* for --efile */
  FILE         *tblfp;          /* for --cmtbl */
  FILE         *efp;            /* for --emap */
  FILE         *gfp;            /* for --gtree */
  FILE         *gtblfp;         /* for --gtbl */
  FILE         *tfp;            /* for --tfile */
  FILE         *occfp;          /* for --occfile */
  FILE         *cp9occfp;       /* for --cp9occfile */
  FILE         *fp7occfp;       /* for --fp7occfile */
  FILE         *cdfp;           /* if --cdump, output file handle for dumping clustered MSAs */
  FILE         *refinefp;       /* if --refine, output file handle for dumping refined MSAs */
  FILE         *rdfp;           /* if --rfile, output file handle for dumping intermediate MSAs during iterative refinement */
};

/* What entropy weighting did for the CM most recently passed through
 * set_effective_seqnumber(), for --ere/--eforce (brief 26_0824-089).
 * cmbuild builds one model at a time, so build_and_calibrate_p7_filter()
 * and output_result() read this for the same model.
 */
enum ere_outcome_e {
  ERE_NONE        = 0,  /* not --eent */
  ERE_MET         = 1,  /* target reached with eff seq # <= the usual cap (nseq or --emaxseq) */
  ERE_SHORT       = 2,  /* target missed at the usual cap; no --eforce */
  ERE_RAISED      = 3,  /* --eforce: target reached by raising eff seq # above nseq */
  ERE_UNREACHABLE = 4   /* --eforce: target missed even at EFORCE_MAX_NEFF */
};
static struct {
  enum ere_outcome_e outcome;
  double             etarget;     /* effective target: max(--ere, length floor) */
  double             max_neff;    /* the cap the final solve used */
  int                esim_forced; /* TRUE if ERE_UNREACHABLE made this model's filter stats simulated (--Esim) */
  double             default_effn; /* ERE_SHORT with --emaxseq: the default solve's eff seq #; else 0 (brief 26_0823-041) */
} g_ere;

/* Whether the CM most recently passed through
 * build_and_calibrate_p7_filter() had its glocal Fwd filter stats
 * simulated because its relative entropy is below the default target
 * and it is outside the lower-entropy predictor's domain
 * (cm_p7_CalibrateDerivedFilterHMMs()), for output_lowre_note()
 * (briefs 26_0824-099/26_0824-102), and whether that CM is entropy-modified, for
 * output_result()'s choice of fastcal predictor (brief 26_0823-031).
 */
static struct {
  int    esim_forced; /* TRUE if simulated for that reason */
  double relent;      /* the CM's mean match relative entropy, as cm_IsEntropyModified() measured it */
  double target;      /* the default target it was compared to */
  int    emod;        /* cm_IsEntropyModified() of the CM as written: TRUE/FALSE; -1 if not yet decided */
} g_lowre;

/* For --eset, the eff seq # default entropy weighting would have given
 * the CM most recently passed through set_effective_seqnumber(), and
 * the ratio of --eset to it, for output_result()'s gate and per-model
 * --eset warning (brief 26_0823-041); ratio < 0 if --eset is off. */
static struct {
  double default_effn;
  double ratio;
} g_eset;

/* --eset/default eff seq # ratios fastcal's E-values were measured at
 * (brief 26_0823-033: 0.10x to 59.5x); outside them cmbuild writes none */
#define ESET_RATIO_MIN  0.10
#define ESET_RATIO_MAX 59.5

/* Glocal E-value parameters that fastcal predicts unreliably, which
 * cmbuild doesn't write (brief 26_0823-043): for --eset at least
 * ESET_GLOCAL_RATIO_MIN times the default eff seq # (brief 26_0823-033:
 * glocal errors ~200-fold at 5-10x), and for models with no base pairs
 * and clen >= NOSS_GLOCAL_CLEN_MIN (brief 26_0823-038). */
#define ESET_GLOCAL_RATIO_MIN  5.0
#define NOSS_GLOCAL_CLEN_MIN   700

/* Why output_result() withheld a CM's glocal E-value parameters, for
 * output_withheld_note() (brief 26_0823-043) */
enum nogl_reason_e {
  NOGL_NONE      = 0,  /* all modes written (or none) */
  NOGL_ESET      = 1,  /* --eset raised eff seq # >= ESET_GLOCAL_RATIO_MIN x the default */
  NOGL_NOSS_LONG = 2   /* no base pairs, clen >= NOSS_GLOCAL_CLEN_MIN */
};

/* Why output_result() wrote no E-value statistics for an entropy-
 * modified CM, for output_no_evalue_note() (brief 26_0823-031) */
enum noev_reason_e {
  NOEV_NONE            = 0,  /* E-value statistics written (or skipped for --pbegin etc.) */
  NOEV_ERE_UNREACHABLE = 1,  /* --eforce at an unreachable --ere target */
  NOEV_NO_ERE_CELLS    = 2,  /* entropy-modified, and the ere predictor has no cells for this model */
  NOEV_EMAXSEQ_MAX     = 3,  /* --ere target missed at an --emaxseq > ESET_RATIO_MAX x the default eff seq # (brief 26_0823-041) */
  NOEV_ESET_RANGE      = 4   /* --eset outside the measured ratio range to the default eff seq # (brief 26_0823-041) */
};

static char usage[]  = "[-options] <cmfile_out> <msafile>";
static char banner[] = "covariance model construction from multiple sequence alignments";

static void   master(const ESL_GETOPTS *go, struct cfg_s *cfg);
static void   process_commandline(int argc, char **argv, ESL_GETOPTS **ret_go, char **ret_cmfile, char **ret_alifile);
static void   output_header(FILE *ofp, const ESL_GETOPTS *go, char *cmfile, char *alifile);
static int    init_cfg(const ESL_GETOPTS *go, struct cfg_s *cfg, char *errbuf);
static int    process_build_workunit(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, ESL_MSA *msa, CM_t **ret_cm, Parsetree_t **ret_mtr, Parsetree_t ***ret_msa_tr);
static int    output_result(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, int msaidx, int cmidx, ESL_MSA *msa, CM_t *cm, Parsetree_t *mtr, Parsetree_t **tr);
static int    output_ere_outcome(const ESL_GETOPTS *go, const struct cfg_s *cfg, ESL_MSA *msa, CM_t *cm);
static int    output_lowre_note(const struct cfg_s *cfg, CM_t *cm);
static int    output_no_evalue_note(const ESL_GETOPTS *go, const struct cfg_s *cfg, CM_t *cm, int reason);
static int    output_eset_note(const ESL_GETOPTS *go, const struct cfg_s *cfg, CM_t *cm, int no_glocal);
static int    output_withheld_note(const ESL_GETOPTS *go, const struct cfg_s *cfg, CM_t *cm, int reason);
static int    check_and_clean_msa(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, ESL_MSA *msa, char **ret_pknot_ss);
static int    set_relative_weights(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, ESL_MSA *msa);
static int    check_fragments(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, ESL_MSA *msa);
static int    mark_fragments(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, ESL_MSA *msa);
static int    build_model(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, int do_print, ESL_MSA *msa, CM_t **ret_cm, Parsetree_t **ret_mtr, Parsetree_t ***ret_msa_tr);
static int    annotate(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, ESL_MSA *msa, CM_t *cm, char *pknot_ss);
static int    set_cm_pknots(CM_t *cm, char *pknot_ss, char *errbuf);
static int    set_model_cutoffs(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, ESL_MSA *msa, CM_t *cm);
static int    set_effective_seqnumber(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, ESL_MSA *msa, CM_t *cm, const Prior_t *pri);
static int    parameterize(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, int do_print, CM_t *cm, const Prior_t *prior, float msa_nseq);
static int    configure_model(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, CM_t *cm, int iter);
static int    set_consensus(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, CM_t *cm);
static int    build_and_calibrate_p7_filter(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, CM_t *cm, int hp7_xform);
static int    determine_hp7_xform(const struct cfg_s *cfg, double *alpha);
static char  *esim_forced_by(const ESL_GETOPTS *go, int filter_is_mlp7);
static int    set_msa_name(const ESL_GETOPTS *go, struct cfg_s *cfg, char *errbuf, ESL_MSA *msa);
static double set_target_relent(const ESL_GETOPTS *go, const ESL_ALPHABET *abc, int clen);
static int    default_effn(const ESL_GETOPTS *go, CM_t *cm, const Prior_t *pri, char *errbuf, double *ret_effn);
static int    refine_msa(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, CM_t *orig_cm, ESL_MSA *input_msa, Parsetree_t **input_msa_tr, CM_t **ret_cm, ESL_MSA **ret_msa, Parsetree_t **ret_mtr, Parsetree_t ***ret_trA, int *ret_niter);
static int    convert_parsetrees_to_unaln_coords(Parsetree_t **tr, ESL_MSA *msa);
/* static void   model_trace_info_dump(FILE *ofp, CM_t *cm, Parsetree_t *tr, char *aseq); */
/* functions for dividing input MSA into clusters */
static int    select_node(ESL_TREE *T, double *diff, double mindiff, int **ret_clust, int *ret_nc, int *ret_best, char *errbuf);
static float  find_mindiff(ESL_TREE *T, double *diff, int target_nc, int **ret_clust, int *ret_nc, float *ret_mindiff, char *errbuf);
static int    MSADivide(ESL_MSA *mmsa, int do_all, int do_mindiff, int do_nc, float mindiff, int target_nc, int do_orig, int *ret_num_msa, ESL_MSA ***ret_cmsa, char *errbuf);
static int    flatten_insert_emissions(CM_t *cm);
static int    print_column_headings(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf);
static void   print_refine_column_headings(const ESL_GETOPTS *go, const struct cfg_s *cfg);
static int    print_countvectors(FILE *fp, CM_t *cm);
static int    dump_emission_info(FILE *fp, CM_t *cm, char *errbuf);
static P7_PRIOR * cm_p7_prior_Read(FILE *fp);
static void  dump_cm_occupancy_values(FILE *fp, CM_t *cm);
static void  dump_cp9_occupancy_values(FILE *fp, char *name, CP9_t *cp9);
static void  dump_fp7_occupancy_values(FILE *fp, char *name, P7_HMM *p7);

int
main(int argc, char **argv)
{
  ESL_GETOPTS     *go = NULL;   /* command line processing                     */
  ESL_STOPWATCH   *w  = esl_stopwatch_Create();
  if(w == NULL) cm_Fail("Memory allocation error, stopwatch could not be created.");
  esl_stopwatch_Start(w);
  struct cfg_s     cfg;

  /* setup logsum lookups (could do this only if nec based on options, but this is safer) */
  init_ilogsum();
  FLogsumInit();
  process_commandline(argc, argv, &go, &(cfg.cmfile), &(cfg.alifile));

  /* Initialize what we can in the config structure (without knowing the alphabet yet).
   * We could assume RNA, but this HMMER3 based approach is more general.
   */
  cfg.ofp        = NULL;	           
  cfg.fmt        = eslMSAFILE_UNKNOWN;     /* possibly reset below */
  cfg.afp        = NULL;	           /* created in init_cfg() */
  cfg.abc        = NULL;	           /* created in init_cfg() */
  cfg.cmoutfp    = NULL;	           /* opened in init_cfg() */
  cfg.postmsafile= esl_opt_GetString(go, "-O"); /* NULL by default */
  cfg.postmsafp  = NULL;                  
  cfg.null       = NULL;	           /* created in init_cfg() */
  cfg.pri        = NULL;                   /* created in init_cfg() */
  cfg.fullmat    = NULL;                   /* read (possibly) in init_cfg() */
  cfg.r          = NULL;	           /* created (possibly) in init_cfg() */
  /* optional output files, opened in init_cfg(), if at all */
  cfg.cfp        = NULL;
  cfg.escfp      = NULL;
  cfg.tblfp      = NULL;
  cfg.efp        = NULL;
  cfg.gfp        = NULL;
  cfg.gtblfp     = NULL;
  cfg.tfp        = NULL;
  cfg.cdfp       = NULL;
  cfg.refinefp   = NULL;
  cfg.rdfp       = NULL;
  cfg.occfp      = NULL;
  cfg.cp9occfp   = NULL;
  cfg.fp7occfp   = NULL;

  if (esl_opt_IsOn(go, "--informat")) {
    cfg.fmt = esl_msafile_EncodeFormat(esl_opt_GetString(go, "--informat"));
    if (cfg.fmt == eslMSAFILE_UNKNOWN)   cm_Fail("%s is not a recognized input sequence file format\n", esl_opt_GetString(go, "--informat"));
    if (cfg.fmt != eslMSAFILE_STOCKHOLM && cfg.fmt != eslMSAFILE_PFAM && cfg.fmt != eslMSAFILE_SELEX) { 
      cm_Fail("%s is an invalid format for cmbuild, must be Stockholm, Pfam, or Selex\n", esl_opt_GetString(go, "--informat"));
    }
  }

  cfg.be_verbose = esl_opt_GetBoolean(go, "--verbose");
  cfg.nali       = 0;	        /* this counter is incremented in master */
  cfg.nnamed     = 0;	        /* 0 or 1 if a single MSA; == nali if multiple MSAs */

  /* check if binary files from cmpress for a model with same name as cmfile already exist,
   * if so we exit and tell user to delete them; if we went ahead and built a model (even 
   * with -F) then subsequent cmalign/cmsearch/cmscan (others) calls would use the press'd
   * binary .i1m file instead of the new one we just built, which would be bad. We could
   * delete the .i1* binary files with -F but that would be the only time any Infernal
   * programs actually delete files, as opposed to overwrite them. This way is safer I 
   * think.
   */
  char       *mfile           = NULL; /* <cmfile>.i1m file: binary CMs along with their (full) filter p7 HMMs, from cmpress */
  char       *ffile           = NULL; /* <cmfile>.i1f file: binary optimized filter p7 profiles, MSV filter part only, from cmpress */
  char       *pfile           = NULL; /* <cmfile>.i1p file: binary optimized filter p7 profiles, remainder (excluding MSV filter), from cmpress */
  char       *ifile           = NULL; /* <cmfile>.i1i file; ssi file, from cmpress */
  char       *ssifile         = NULL; /* <cmfile>.ssi file; ssi file, from cmfetch --index */
  if (esl_sprintf(&mfile,   "%s.i1m",   cfg.cmfile) != eslOK) cm_Fail("esl_sprintf() failed");
  if (esl_sprintf(&ffile,   "%s.i1f",   cfg.cmfile) != eslOK) cm_Fail("esl_sprintf() failed");
  if (esl_sprintf(&pfile,   "%s.i1p",   cfg.cmfile) != eslOK) cm_Fail("esl_sprintf() failed");
  if (esl_sprintf(&ifile,   "%s.i1i",   cfg.cmfile) != eslOK) cm_Fail("esl_sprintf() failed");
  if (esl_sprintf(&ssifile, "%s.i1ssi", cfg.cmfile) != eslOK) cm_Fail("esl_sprintf() failed");
  if (esl_FileExists(mfile))   cm_Fail("Binary CM file %s already exists; you must delete old cmpress %s.i1* files first", mfile, cfg.cmfile);
  if (esl_FileExists(ffile))   cm_Fail("Binary MSV filter file %s already exists; you must delete old cmpress %s.i1* files first", ffile, cfg.cmfile);
  if (esl_FileExists(pfile))   cm_Fail("Binary optimized profile file %s already exists; you must delete old cmpress %s.i1* files first", pfile, cfg.cmfile);
  if (esl_FileExists(ifile))   cm_Fail("Binary SSI index file %s already exists; you must delete old cmpress %s.i1* files first", ifile, cfg.cmfile);
  if (esl_FileExists(ssifile)) cm_Fail("Binary SSI index file %s already exists; you must delete this old cmfetch index file first", ssifile, cfg.cmfile);
  free(mfile);
  free(ffile);
  free(pfile);
  free(ifile);
  free(ssifile);

  /* check if cmfile already exists, if it does and -F was not enabled then die */
  if ((! esl_opt_GetBoolean(go, "-F")) && esl_FileExists(cfg.cmfile)) { 
    cm_Fail("CM file %s already exists. Either use -F to overwrite it, rename it, or delete it.", cfg.cmfile); 
  }

  /* do work */
  master(go, &cfg);

  /* Clean up the cfg. */
  /* close all output files */
  if (cfg.postmsafp || cfg.cfp || cfg.escfp || cfg.tblfp || cfg.efp || cfg.gfp || cfg.gtblfp || cfg.tfp || cfg.cdfp || cfg.refinefp || cfg.rdfp || cfg.occfp || cfg.cp9occfp || cfg.fp7occfp) { 
    fprintf(cfg.ofp, "#\n");
  }
  if (cfg.postmsafp != NULL) {
    fprintf(cfg.ofp, "# Processed and annotated MSAs saved to file %s.\n", esl_opt_GetString(go, "-O")); 
    fclose(cfg.postmsafp); 
  }
  if (cfg.cfp != NULL) {
    fprintf(cfg.ofp, "# Count vectors saved in file %s.\n", esl_opt_GetString(go, "--cfile"));
    fclose(cfg.cfp); 
  }
  if (cfg.escfp != NULL) {
    fprintf(cfg.ofp, "# Emission score information saved in file %s.\n", esl_opt_GetString(go, "--efile"));
    fclose(cfg.escfp); 
  }
  if (cfg.tblfp != NULL) {
    fprintf(cfg.ofp, "# CM topology description saved in file %s.\n", esl_opt_GetString(go, "--cmtbl"));
    fclose(cfg.tblfp); 
  }
  if (cfg.efp != NULL) {
    fprintf(cfg.ofp, "# CM emit map saved in file %s.\n", esl_opt_GetString(go, "--emap"));
    fclose(cfg.efp); 
  }
  if (cfg.gfp != NULL) {
    fprintf(cfg.ofp, "# Guide tree description saved in file %s.\n", esl_opt_GetString(go, "--gtree"));
    fclose(cfg.gfp); 
  }
  if (cfg.gtblfp != NULL) {
    fprintf(cfg.ofp, "# Guide tree tabular description saved in file %s.\n", esl_opt_GetString(go, "--gtbl"));
    fclose(cfg.gtblfp); 
  }
  if (cfg.tfp != NULL) {
    fprintf(cfg.ofp, "# Implicit parsetrees of seqs from input alignment saved in file %s.\n", esl_opt_GetString(go, "--tfile"));
    fclose(cfg.tfp); 
  }
  if (cfg.cdfp != NULL) {
    fprintf(cfg.ofp, "# Alignments for each cluster saved in file %s.\n", esl_opt_GetString(go, "--cdump"));
    fclose(cfg.cdfp); 
  }
  if (cfg.refinefp != NULL) {
    fprintf(cfg.ofp, "# Refined alignments used to build CMs saved in file %s.\n", esl_opt_GetString(go, "--refine"));
    fclose(cfg.refinefp); 
  }
  if (cfg.rdfp != NULL) {
    fprintf(cfg.ofp, "# Intermediate alignments from MSA refinement saved in file %s.\n", esl_opt_GetString(go, "--rdump"));
    fclose(cfg.rdfp); 
  }
  if (cfg.occfp != NULL) {
    fprintf(cfg.ofp, "# Expected occupancy values for each CM state saved in file %s.\n", esl_opt_GetString(go, "--occfile"));
    fclose(cfg.occfp); 
  }
  if (cfg.cp9occfp != NULL) {
    fprintf(cfg.ofp, "# Expected occupancy values for each CM CP9 HMM state saved in file %s.\n", esl_opt_GetString(go, "--cp9occfile"));
    fclose(cfg.cp9occfp); 
  }
  if (cfg.fp7occfp != NULL) {
    fprintf(cfg.ofp, "# Expected occupancy values for each filter P7 HMM state saved in file %s.\n", esl_opt_GetString(go, "--fp7occfile"));
    fclose(cfg.fp7occfp); 
  }

  if (cfg.afp        != NULL) esl_msafile_Close(cfg.afp);
  if (cfg.abc        != NULL) esl_alphabet_Destroy(cfg.abc);
  if (cfg.cmoutfp    != NULL) fclose(cfg.cmoutfp);
  if (cfg.pri        != NULL) Prior_Destroy(cfg.pri);
  if (cfg.null       != NULL) free(cfg.null);
  if (cfg.r          != NULL) esl_randomness_Destroy(cfg.r);

  esl_stopwatch_Stop(w);
  fprintf(cfg.ofp, "#\n");
  esl_stopwatch_Display(cfg.ofp, w, "# CPU time: ");
  esl_stopwatch_Destroy(w);

  if (esl_opt_IsOn(go, "-o")) { fclose(cfg.ofp); }
  esl_getopts_Destroy(go);
  return 0;
}

static void
master(const ESL_GETOPTS *go, struct cfg_s *cfg)
{
  int      status;
  char     errbuf[eslERRBUFSIZE];
  ESL_MSA *msa = NULL;
  CM_t    *cm = NULL;
  Parsetree_t  *mtr;
  Parsetree_t **tr;
  int          i = 0;
  int      niter = 0;
  /* new_* data structures, created in refine_msa() if --refine enabled */
  CM_t         *new_cm;  
  Parsetree_t  *new_mtr;
  Parsetree_t **new_tr;
  ESL_MSA      *new_msa;
  /* cluster option related variables */
  int          do_cluster; /* TRUE if --ctarget || --cmaxid || --call */
  int          do_ctarget; /* TRUE if --ctarget */
  int          do_cmindiff; /* TRUE if --cmaxid  */
  int          do_call;    /* TRUE if --call */
  int          nc;         /* number of clusters, only != 0 if do_ctarget */
  float        mindiff;    /* minimum fractional diff b/t clusters, only != 0. if do_cmindiff */
  int          ncm = 1;    /* number of CMs to be built for current MSA */
  int          c   = 0;    /* counter over CMs built for a single MSA */
  ESL_MSA    **cmsa;       /* pointer to cluster MSAs to build CMs from */

   if ((status = init_cfg(go, cfg, errbuf)) != eslOK) cm_Fail(errbuf);

   /* Wire cm_LocalMu() configuration globals from command-line options.
    * These must be set before cm_FastCalibrate() is called.
    */
   /* Brief 23 small-CM lambda controls. --smallcm-lambda/--smallcm-clenmax
    * act on the ridge path so they apply regardless of --no-localmu. */
   if (esl_opt_IsUsed(go, "--smallcm-lambda"))
     g_smallcm_lambda = esl_opt_GetReal(go, "--smallcm-lambda");
   g_smallcm_clen_max = esl_opt_GetInteger(go, "--smallcm-clenmax");

   /* brief 41: ship default is mini-sim OFF (ridge-only). --localmu turns it
    * back on for A/B and experiments; --no-localmu is accepted as an explicit
    * form of the default for backwards-compat with older benchmark scripts.
    */
   if (esl_opt_GetBoolean(go, "--localmu")) {
     g_localmu_on   = 1;
     g_localmu_smallonly = esl_opt_GetBoolean(go, "--localmu-smallonly") ? 1 : 0;
     /* --localmu-fitlambda is the ship default (g_localmu_fitlambda=1);
      * the flag is accepted to make arm-A intent explicit. */
     if (esl_opt_GetBoolean(go, "--localmu-fitlambda")) g_localmu_fitlambda = 1;
     if (esl_opt_IsUsed(go, "--localmu-N"))
        g_localmu_N = esl_opt_GetInteger(go, "--localmu-N");
     g_localmu_seed = esl_opt_GetInteger(go, "--localmu-seed");
     g_localmu_wcap = esl_opt_GetBoolean(go, "--localmu-nowcap") ? 0 : 1;
     g_localmu_lambda_lc = esl_opt_IsUsed(go, "--localmu-lc-lambda")
                           ? esl_opt_GetReal(go, "--localmu-lc-lambda") : -1.0;
     g_localmu_lambda_li = esl_opt_IsUsed(go, "--localmu-li-lambda")
                           ? esl_opt_GetReal(go, "--localmu-li-lambda") : -1.0;
     g_localmu_L = esl_opt_IsUsed(go, "--localmu-L")
                   ? esl_opt_GetInteger(go, "--localmu-L") : -1;
     if (esl_opt_IsUsed(go, "--localmu-beta"))
        g_localmu_beta = esl_opt_GetReal(go, "--localmu-beta");
     if (esl_opt_IsUsed(go, "--localmu-score-dump"))
        g_localmu_score_dump = esl_opt_GetString(go, "--localmu-score-dump");
     g_localmu_K_from_sim = esl_opt_GetBoolean(go, "--localmu-K-from-sim") ? 1 : 0;
   }

   output_header(cfg->ofp, go, cfg->cmfile, cfg->alifile);

  cfg->nali = 0;
  cfg->ncm_total = 0;

  do_ctarget  = esl_opt_IsOn(go, "--ctarget");
  do_cmindiff = esl_opt_IsOn(go, "--cmaxid");
  do_call     = esl_opt_GetBoolean(go, "--call");
  do_cluster = (do_ctarget || do_cmindiff || do_call) ? TRUE : FALSE;
  if((do_ctarget + do_cmindiff + do_call) > TRUE) cm_Fail("More than one of --ctarget, --cmaxid, --call were enabled, shouldn't happen.");

  nc      = do_ctarget  ? esl_opt_GetInteger(go, "--ctarget")    : 0;
  mindiff = do_cmindiff ? (1. - esl_opt_GetReal(go, "--cmaxid")) : 0.;

  while ((status = esl_msafile_Read(cfg->afp, &msa)) != eslEOF)
    {
      if (status != eslOK) esl_msafile_ReadFailure(cfg->afp, status);
      cfg->nali++;  

      if(set_msa_name(go, cfg, errbuf, msa) != eslOK) cm_Fail(errbuf);
      if(msa->name == NULL)                           cm_Fail("Error naming MSA");
      ncm = 1;     /* default: only build 1 CM for each MSA in alignment file */

      if(do_cluster) /* divide input MSA into clusters, and build CM from each cluster */
        {
          if((status = MSADivide(msa, do_call, do_cmindiff, do_ctarget, mindiff, nc,
                                 esl_opt_GetBoolean(go, "--corig"), &ncm, &cmsa, errbuf)) != eslOK) cm_Fail(errbuf);
          esl_msa_Destroy(msa); /* we've copied the master msa into cmsa[ncm], we can delete this copy */
        }
      for(c = 0; c < ncm; c++)
        {
          cfg->ncm_total++;  
          if(do_cluster) {
            msa = cmsa[c];
            if(esl_opt_GetString(go, "--cdump") != NULL) { 
              if((status = esl_msafile_Write(cfg->cdfp, msa, eslMSAFILE_STOCKHOLM)) != eslOK)
                cm_Fail("--cdump related esl_msafile_Write() call failed.");
            }
          }

          /* if being verbose, print some stuff about what we're about to do.
           */
          if (cfg->be_verbose) {
            fprintf(cfg->ofp, "Alignment:           %s\n",           msa->name);
            fprintf(cfg->ofp, "Number of sequences: %d\n",           msa->nseq);
            fprintf(cfg->ofp, "Number of columns:   %" PRId64 "\n",  msa->alen);
            if(esl_opt_GetString(go, "--rsearch") != NULL)
              printf ("RIBOSUM Matrix:      %s\n",  cfg->fullmat->name);
            fputs("", cfg->ofp);
            fflush(cfg->ofp);
          }

          /* msa -> cm */
          if ((status = process_build_workunit(go, cfg, errbuf, msa, &cm, &mtr, &tr)) != eslOK) {
            /* a model too long for this build (cm_CheckConsensusLength()) is
             * rejected before it is built: if no CM was written yet, don't
             * leave an empty CM file behind */
            if (status == eslERANGE && ftell(cfg->cmoutfp) == 0) { fclose(cfg->cmoutfp); cfg->cmoutfp = NULL; remove(cfg->cmfile); }
            cm_Fail(errbuf);
          }
          /* optionally, iterate over cm -> parsetrees -> msa -> cm ... until convergence, via EM or Gibbs */
          if ( esl_opt_IsOn(go, "--refine")) {
            fprintf(cfg->ofp, "#\n");
            fprintf(cfg->ofp, "# Refining MSA for CM: %s (aln: %4d cm: %6d)\n", cm->name, cfg->nali, cfg->ncm_total);
            if ((status = refine_msa(go, cfg, errbuf, cm, msa, tr, &new_cm, &new_msa, &new_mtr, &new_tr, &niter)) != eslOK) cm_Fail(errbuf);
            if(cm != new_cm) FreeCM(cm); 
            cm = new_cm; 
            /* with -l, the CM was local during refinement, so its filter and
             * HMM-only HMMs weren't derived yet; now it is global again */
            if (! (cm->flags & CMH_FP7)) {
              if ((status = build_and_calibrate_p7_filter(go, cfg, errbuf, cm, determine_hp7_xform(cfg, cm->hp7_alpha))) != eslOK) cm_Fail(errbuf);
            }
            if (niter > 1) { /* if niter == 1, we didn't make a new mtr, or tr, so we don't free them */
              for(i = 0; i < msa->nseq; i++) FreeParsetree(tr[i]);
              free(tr);
              tr = new_tr;
              FreeParsetree(mtr);
              mtr = new_mtr;
              esl_msa_Destroy(msa);
              msa = new_msa;
            } 
          }	  
          /* output cm */
          if ((status = output_result(go, cfg, errbuf, cfg->nali, cfg->ncm_total, msa,  cm, mtr, tr)) != eslOK) cm_Fail(errbuf);

          if(cfg->be_verbose) { 
            fprintf(cfg->ofp, "\n");
            SummarizeCM(cfg->ofp, cm);  
            fprintf(cfg->ofp, "//\n");
          }

          FreeCM(cm);
          fflush(cfg->cmoutfp);

          if(tr != NULL) {
            for(i = 0; i < msa->nseq; i++) FreeParsetree(tr[i]);
            free(tr);
          }
          if(mtr != NULL) FreeParsetree(mtr);

          esl_msa_Destroy(msa);
        }
    }
  if(do_cluster) free(cmsa);
  if(cfg->fullmat != NULL) FreeMat(cfg->fullmat);
  return;
}


static void
process_commandline(int argc, char **argv, ESL_GETOPTS **ret_go, char **ret_cmfile, char **ret_alifile)
{
  ESL_GETOPTS *go        = NULL;
  int          do_dev    = FALSE;   // set to TRUE if --devhelp used
  char         devnote[] = " (*)";  // footnote asterisk appended to help sections that expand with --devhelp

  if ((go = esl_getopts_Create(options))     == NULL)     esl_fatal("Internal failure creating options object");
  if (esl_opt_ProcessEnvironment(go)         != eslOK)  { esl_fprintf(stderr, "Failed to process environment: %s\n", go->errbuf);  goto ERROR; } // ERROR block here puts additional useful
  if (esl_opt_ProcessCmdline(go, argc, argv) != eslOK)  { esl_fprintf(stderr, "Failed to parse command line: %s\n",  go->errbuf);  goto ERROR; } // user-directed cmdline usage stuff to stderr
  if (esl_opt_VerifyConfig(go)               != eslOK)  { esl_fprintf(stderr, "Failed to parse command line: %s\n",  go->errbuf);  goto ERROR; }

  // "brief" help format:
  do_dev = esl_opt_GetBoolean(go, "--devhelp") ? TRUE : FALSE;
  if (do_dev || esl_opt_GetBoolean(go, "-h"))
    {
      if (argc != 2) esl_fatal("Incorrect usage: to get brief help, use -h (or --devhelp) alone");

      cm_banner(stdout, "cmbuild", banner);  // use progname not argv[0]: versioning, not invocation
      esl_usage(stdout, argv[0], usage);     // whereas this is invocation

      esl_printf("\nBasic options:\n");                                                  esl_opt_DisplayHelp(stdout, go, 1, 2, 100); /* 1= group; 2 = indentation; 100=textwidth*/
      esl_printf("\nAlternative model construction strategies:\n");                      esl_opt_DisplayHelp(stdout, go, 2, 2, 100);

      esl_printf("\nOther model construction options%s:\n", do_dev ? "" : devnote);      esl_opt_DisplayHelp(stdout, go, 3, 2, 100);
      if (do_dev) esl_opt_DisplayHelp(stdout, go, 103, 2, 100);

      esl_printf("\nAlternative relative sequence weighting strategies:\n");             esl_opt_DisplayHelp(stdout, go, 4, 2, 100);
      esl_printf("\nAlternative effective sequence weighting strategies:\n");            esl_opt_DisplayHelp(stdout, go, 5, 2, 100);

      /* the only HMM filter construction option left is the --p7ml no-op (brief 26_0821-162) */
      if (do_dev) { esl_printf("\nOptions for HMM filter construction:\n");  esl_opt_DisplayHelp(stdout, go, 106, 2, 100); }

      esl_printf("\nOptions for HMM filter calibration%s:\n", do_dev ? "" : devnote);    esl_opt_DisplayHelp(stdout, go, 7, 2, 100);
      if (do_dev) esl_opt_DisplayHelp(stdout, go, 107, 2, 100);

      esl_printf("\nOptions for refining the input alignment%s:\n", do_dev ? "" : devnote); esl_opt_DisplayHelp(stdout, go, 8, 2, 100);
      if (do_dev) esl_opt_DisplayHelp(stdout, go, 108, 2, 100);

      if (do_dev) {
        esl_printf("\nDeveloper options for verbose output/debugging:\n");               esl_opt_DisplayHelp(stdout, go, 109, 2, 100);
        esl_printf("\nOptions for building multiple CMs after clustering input MSA:\n"); esl_opt_DisplayHelp(stdout, go, 110, 2, 100);
        esl_printf("\nOptions for experimental local begin/end modes:\n");               esl_opt_DisplayHelp(stdout, go, 111, 2, 100);
      } else
        esl_printf("\n(*) Use --devhelp to show additional expert options.\n");
      exit(0);
    }

  // versioning info
  if (esl_opt_GetBoolean(go, "--version"))
    {
      if (argc != 2) esl_fatal("Incorrect usage: to get version info, use --version alone");
      esl_printf("%s %s\n", "cmbuild", INFERNAL_VERSION);  // use progname here: versioning, not invocation
      exit(0);
    }

  if (esl_opt_ArgNumber(go)                  != 2)    { esl_fprintf(stderr, "Incorrect number of command line arguments.\n");           goto ERROR; }
  if ((*ret_cmfile  = esl_opt_GetArg(go, 1)) == NULL) { esl_fprintf(stderr, "Failed to get <cmfile_out> argument on command line.\n");  goto ERROR; }
  if ((*ret_alifile = esl_opt_GetArg(go, 2)) == NULL) { esl_fprintf(stderr, "Failed to get <alifile> argument on command line.\n");     goto ERROR; }

  if (strcmp(*ret_cmfile, "-") == 0) {
    esl_fprintf(stderr, "Can't write <cmfile_out> to stdout: don't use '-'\n"); goto ERROR;
  }
  if (strcmp(*ret_alifile, "-") == 0 && ! esl_opt_IsOn(go, "--informat")) {
    esl_fprintf(stderr, "Must specify --informat to read <alifile> from stdin ('-')\n"); goto ERROR;
  }

  *ret_go     = go;

  return;

 ERROR:  // all errors handled here are user errors, so be polite.
  esl_usage(stderr, argv[0], usage);   // use argv[0] because this is about invocation, not version
  esl_fprintf(stderr, "\nwhere basic options are:\n");
  esl_opt_DisplayHelp(stderr, go, 1, 2, 100); // 1= group; 2 = indentation; 100=textwidth
  esl_fprintf(stderr, "\nTo see more help on available options, do %s -h\n\n", argv[0]);
  exit(1);
}

static void
output_header(FILE *ofp, const ESL_GETOPTS *go, char *cmfile, char *alifile)
{
  cm_banner(ofp, go->argv[0], banner);
  fprintf(ofp, "# CM file:                                            %s\n", cmfile);
  fprintf(ofp, "# alignment file:                                     %s\n", alifile);

  if (esl_opt_IsUsed(go, "-n"))            { fprintf(ofp, "# name (the single) CM:                               %s\n",   esl_opt_GetString(go, "-n")); }
  if (esl_opt_IsUsed(go, "-F"))            { fprintf(ofp, "# overwrite CM file if necessary:                     yes\n"); }
  if (esl_opt_IsUsed(go, "-o"))            { fprintf(ofp, "# output directed to file:                            %s\n",   esl_opt_GetString(go, "-o")); }
  if (esl_opt_IsUsed(go, "-O"))            { fprintf(ofp, "# processed alignment resaved to:                     %s\n",   esl_opt_GetString(go, "-O")); }
  if (esl_opt_IsUsed(go, "--symfrac"))     { fprintf(ofp, "# minimum symbol fraction in a consensus column:      %g\n",   esl_opt_GetReal(go, "--symfrac")); }
  if (esl_opt_IsUsed(go, "--fragthresh"))  { fprintf(ofp, "# seq called frag if L <= x*alen:                     %.3f\n", esl_opt_GetReal(go, "--fragthresh")); }
  if (esl_opt_IsUsed(go, "--hand"))        { fprintf(ofp, "# use #=GC RF annotation to define consensus columns: yes\n"); }
  if (esl_opt_IsUsed(go, "--null"))        { fprintf(ofp, "# read null model from file:                          %s\n", esl_opt_GetString(go, "--null")); }
  if (esl_opt_IsUsed(go, "--prior"))       { fprintf(ofp, "# read prior from file:                               %s\n", esl_opt_GetString(go, "--prior")); }
  if (esl_opt_IsUsed(go, "--noss"))        { fprintf(ofp, "# ignore secondary structure, if any:                 yes\n"); }
  if (esl_opt_IsUsed(go, "--sscons"))      { fprintf(ofp, "# define consensus structure from #=GC annotation:    %s\n", esl_opt_GetString(go, "--sscons")); }
  if (esl_opt_IsUsed(go, "--rsearch"))     { fprintf(ofp, "# RSEARCH parameterization mode w/RIBOSUM mx file:    %s\n", esl_opt_GetString(go, "--rsearch")); }
  if (esl_opt_IsUsed(go, "--consrf"))      { fprintf(ofp, "# rewrite RF as consensus sequence with --hand:       yes\n"); }
  if (esl_opt_IsUsed(go, "--betaW"))       { fprintf(ofp, "# tail loss probability for defining W:               %g\n", esl_opt_GetReal(go, "--betaW")); }
  if (esl_opt_IsUsed(go, "--beta1"))       { fprintf(ofp, "# tail loss probability for defining tight QDBs:      %g\n", esl_opt_GetReal(go, "--beta1")); }
  if (esl_opt_IsUsed(go, "--beta2"))       { fprintf(ofp, "# tail loss probability for defining loose QDBs:      %g\n", esl_opt_GetReal(go, "--beta2")); }
  if (esl_opt_IsUsed(go, "--informat"))    { fprintf(ofp, "# input format specified as:                          %s\n", esl_opt_GetString(go, "--informat")); }
  if (esl_opt_IsUsed(go, "--v1p0"))        { fprintf(ofp, "# v1.0 parameterization mode:                         on\n"); }
  if (esl_opt_IsUsed(go, "--p56"))         { fprintf(ofp, "# use default priors from v0.56 through v1.0.2:       yes\n"); }
  if (esl_opt_IsUsed(go, "--iins"))        { fprintf(ofp, "# allowing informative insert emission probabilities: yes\n"); }
  if (esl_opt_IsUsed(go, "--iflank"))      { fprintf(ofp, "# allowing informative ROOT_IL/IR transition probs:   yes\n"); }
  if (esl_opt_IsUsed(go, "--nobalance"))   { fprintf(ofp, "# do default rebalancing of CM:                       no\n"); }
  if (esl_opt_IsUsed(go, "--nodetach"))    { fprintf(ofp, "# do default detachment of flawed ambiguous inserts:  no\n"); }
  if (esl_opt_IsUsed(go, "--elself"))      { fprintf(ofp, "# local end (EL) self loop probability:               %g\n", esl_opt_GetReal(go, "--elself")); }        
  if (esl_opt_IsUsed(go, "--n2omega"))     { fprintf(ofp, "# prior probability of null2 model (if used):         %g\n", esl_opt_GetReal(go, "--n2omega")); }
  if (esl_opt_IsUsed(go, "--n3omega"))     { fprintf(ofp, "# prior probability of null3 model (if used):         %g\n", esl_opt_GetReal(go, "--n3omega")); } 
  if (esl_opt_IsUsed(go, "--wpb"))         { fprintf(ofp, "# relative weighting scheme:                          Henikoff PB\n"); }
  if (esl_opt_IsUsed(go, "--wgsc"))        { fprintf(ofp, "# relative weighting scheme:                          G/S/C\n"); }
  if (esl_opt_IsUsed(go, "--wnone"))       { fprintf(ofp, "# relative weighting scheme:                          none\n"); }
  if (esl_opt_IsUsed(go, "--wgiven"))      { fprintf(ofp, "# relative weighting scheme:                          wts from MSA file\n"); }
  if (esl_opt_IsUsed(go, "--wblosum"))     { fprintf(ofp, "# relative weighting scheme:                          BLOSUM filter\n"); } 
  if (esl_opt_IsUsed(go, "--wid"))         { fprintf(ofp, "# frac id cutoff for BLOSUM wgts:                     %f\n", esl_opt_GetReal(go, "--wid")); }

  if (esl_opt_IsUsed(go, "--eent"))        { fprintf(ofp, "# effective seq number scheme:                        entropy weighting\n"); }
  if (esl_opt_IsUsed(go, "--enone"))       { fprintf(ofp, "# effective seq number scheme:                        none\n"); }
  if (esl_opt_IsUsed(go, "--ere"))         { fprintf(ofp, "# minimum rel entropy target:                         %f bits\n",   esl_opt_GetReal(go, "--ere")); }
  if (esl_opt_IsUsed(go, "--eset"))        { fprintf(ofp, "# effective seq number:                               set to %f\n", esl_opt_GetReal(go, "--eset")); }
  if (esl_opt_IsUsed(go, "--eminseq"))     { fprintf(ofp, "# minimum effective sequence number allowed:          %g\n", esl_opt_GetReal(go, "--eminseq")); }
  if (esl_opt_IsUsed(go, "--emaxseq"))     { fprintf(ofp, "# maximum effective sequence number allowed:          %g\n", esl_opt_GetReal(go, "--emaxseq")); }
  if (esl_opt_IsUsed(go, "--eforce"))      { fprintf(ofp, "# let eff seq # exceed nseq to reach --ere target:    yes\n"); }
  if (esl_opt_IsUsed(go, "--ehmmre"))      { fprintf(ofp, "# minimum ML CP9 HMM rel entropy target:              %f bits\n",   esl_opt_GetReal(go, "--ehmmre")); }
  if (esl_opt_IsUsed(go, "--esigma"))      { fprintf(ofp, "# entropy target sigma parameter:                     %f bits\n",   esl_opt_GetReal(go, "--esigma")); }

  if (esl_opt_IsUsed(go, "--refine"))      { fprintf(ofp, "# input alignment refinement prior to model building: on\n"); }
  if (esl_opt_IsUsed(go, "-l"))            { fprintf(ofp, "# model configuration for aln refinement:             local\n"); }
  if (esl_opt_IsUsed(go, "--gibbs"))       { fprintf(ofp, "# Gibbs sampling (instead of EM) for aln refinement:  on\n"); }
  if (esl_opt_IsUsed(go, "--seed"))  {
    if (esl_opt_GetInteger(go, "--seed") == 0) { fprintf(ofp,"# random number seed:                                  one-time arbitrary\n"); }
    else                                       { fprintf(ofp,"# random number seed set to:                           %d\n", esl_opt_GetInteger(go, "--seed")); }
  }
  if (esl_opt_IsUsed(go, "--notrunc"))     { fprintf(ofp, "# use truncated aln algorithms for aln refinement:    no\n"); }
  if (esl_opt_IsUsed(go, "--cyk"))         { fprintf(ofp, "# use the CYK algorithm instead of optimal accuracy:  yes\n"); }
  if (esl_opt_IsUsed(go, "--nonbanded"))   { fprintf(ofp, "# use HMM bands for accelerating aln refinement:      no\n"); }
  if (esl_opt_IsUsed(go, "--indi"))        { fprintf(ofp, "# print individual seq scores during aln refinement:  yes\n"); }
  if (esl_opt_IsUsed(go, "--fins"))        { fprintf(ofp, "# flush inserts left/rigth during aln refinement:     yes\n"); }
  if (esl_opt_IsUsed(go, "--tau"))         { fprintf(ofp, "# tail loss probability for HMM bands set to:         %g\n", esl_opt_GetReal(go, "--tau")); }
  if (esl_opt_IsUsed(go, "--mxsize"))      { fprintf(ofp, "# maximum DP matrix size set to:                      %.2f Mb\n", esl_opt_GetReal(go, "--mxsize")); }
  if (esl_opt_IsUsed(go, "--rdump"))       { fprintf(ofp, "# printing intermediate alns during aln refnment to:  %s\n", esl_opt_GetString(go, "--rdump")); }

  if (esl_opt_IsUsed(go, "--EmN"))         { fprintf(ofp, "# seq number for filter HMM MSV Gumbel mu fit:        %d\n", esl_opt_GetInteger(go, "--EmN")); }
  if (esl_opt_IsUsed(go, "--EvN"))         { fprintf(ofp, "# seq number for filter HMM Vit Gumbel mu fit:        %d\n", esl_opt_GetInteger(go, "--EvN")); }
  if (esl_opt_IsUsed(go, "--ElfN"))        { fprintf(ofp, "# seq number for filter HMM local Fwd Gumbel mu fit:  %d\n", esl_opt_GetInteger(go, "--ElfN")); }
  if (esl_opt_IsUsed(go, "--EgfN"))        { fprintf(ofp, "# seq number for filter HMM glocal Fwd Gumbel mu fit: %d\n", esl_opt_GetInteger(go, "--EgfN")); }
  if (esl_opt_IsUsed(go, "--Elftp"))       { fprintf(ofp, "# tail fit frac for filter HMM local Fwd Gumbel fit:  %g\n", esl_opt_GetReal(go, "--Elftp")); }
  if (esl_opt_IsUsed(go, "--Egftp"))       { fprintf(ofp, "# tail fit frac for filter HMM glocal Fwd Gumbel fit: %g\n", esl_opt_GetReal(go, "--Egftp")); }
  /* --Esim, given or forced; see esim_forced_by() (brief 26_0824-087).
   * Every filter HMM is now the CM's ML HMM, so --eset 0 always reaches
   * it (brief 26_0821-162). */
  {
    int eset0 = (esl_opt_IsOn(go, "--eset") && esl_opt_GetReal(go, "--eset") == 0.) ? TRUE : FALSE;
    if      (esl_opt_GetBoolean(go, "--Esim")) { fprintf(ofp, "# simulate glocal Fwd filter HMM stats (--Esim):      yes (slower)\n"); }
    else if (esl_opt_IsUsed(go, "--prior"))    { fprintf(ofp, "# --prior given: glocal Forward stats will be simulated (--Esim); this is slower.\n"); }
    else if (eset0)                            { fprintf(ofp, "# --eset 0 given: glocal Forward stats will be simulated (--Esim); this is slower.\n"); }
  }
  /* --eset builds are entropy-modified: fastcal predicts their CM
   * E-value parameters with predictors that were not trained on them
   * (brief 26_0823-031). Each model also gets a line with its measured
   * accuracy band (output_eset_note()). cmcalibrate's own accuracy, one
   * run, 95% of models at 10 random hits/Mb: 1.6x-3.4x either way,
   * including the reference's noise (brief 26_0823-033). */
  if (esl_opt_IsOn(go, "--eset")) {
    fprintf(ofp, "# WARNING: E-value parameters that cmbuild predicts are less accurate for --eset models,\n");
    fprintf(ofp, "# more so the further --eset is from the model's default effective sequence number.\n");
    fprintf(ofp, "# For more accurate E-values (typically within 2-3-fold), run 'cmcalibrate' on the CM file.\n");
  }
  if (esl_opt_IsUsed(go, "--Ereal"))       { fprintf(ofp, "# sample realistic, not iid seqs for HMM calibration: yes\n"); }
  if (esl_opt_IsUsed(go, "--Enull3"))      { fprintf(ofp, "# use null3 correction during HMM calibration:        yes\n"); }
  if (esl_opt_IsUsed(go, "--Ebias"))       { fprintf(ofp, "# use bias correction during HMM calibration:         yes\n"); }
  if (esl_opt_IsUsed(go, "--Ebig"))        { fprintf(ofp, "# large samples for HMM calibration:                  yes\n"); }
  if (esl_opt_IsUsed(go, "--Elcmult"))     { fprintf(ofp, "# cm->clen multiplier for HMM local calib seq len:    %f\n", esl_opt_GetReal(go, "--Elcmult")); }
  if (esl_opt_IsUsed(go, "--Egcmult"))     { fprintf(ofp, "# cm->clen multiplier for HMM glocal calib seq len:   %f\n", esl_opt_GetReal(go, "--Egcmult")); }
  if (esl_opt_IsUsed(go, "--ElL"))         { fprintf(ofp, "# seq length for local filter HMM calibration:        %d\n", esl_opt_GetInteger(go, "--ElL")); }
  if (esl_opt_IsUsed(go, "--EgL"))         { fprintf(ofp, "# seq length for glocal filter HMM calibration:       %d\n", esl_opt_GetInteger(go, "--EgL")); }
  if (esl_opt_IsUsed(go, "--Eseed"))       { fprintf(ofp, "# RNG seed for p7 calibration:                        %d\n", esl_opt_GetInteger(go, "--Eseed")); }

  if (esl_opt_IsUsed(go, "--verbose"))     { fprintf(ofp, "# verbose mode:                                       on\n"); }
  if (esl_opt_IsUsed(go, "--cfile"))       { fprintf(ofp, "# saving count vectors to file:                       %s\n", esl_opt_GetString(go, "--cfile")); }
  if (esl_opt_IsUsed(go, "--efile"))       { fprintf(ofp, "# saving emission score information to file:          %s\n", esl_opt_GetString(go, "--efile")); }
  if (esl_opt_IsUsed(go, "--tfile"))       { fprintf(ofp, "# saving individual sequence parsetrees to file:      %s\n", esl_opt_GetString(go, "--tfile")); }
  if (esl_opt_IsUsed(go, "--cmtbl"))       { fprintf(ofp, "# saving tabular description of CM topology to file:  %s\n", esl_opt_GetString(go, "--cmtbl")); }
  if (esl_opt_IsUsed(go, "--emap"))        { fprintf(ofp, "# saving consensus emit map to file:                  %s\n", esl_opt_GetString(go, "--emap")); }
  if (esl_opt_IsUsed(go, "--gtree"))       { fprintf(ofp, "# saving tree description of master tree to file:     %s\n", esl_opt_GetString(go, "--gtree")); }
  if (esl_opt_IsUsed(go, "--gtbl"))        { fprintf(ofp, "# saving tabular description of master tree to file:  %s\n", esl_opt_GetString(go, "--gtbl")); }
  if (esl_opt_IsUsed(go, "--occfile"))     { fprintf(ofp, "# saving CM expected occupancy values to file:        %s\n", esl_opt_GetString(go, "--occfile")); }
  if (esl_opt_IsUsed(go, "--cp9occfile"))  { fprintf(ofp, "# saving ML CP9 expected occupancy values to file:    %s\n", esl_opt_GetString(go, "--cp9occfile")); }
  if (esl_opt_IsUsed(go, "--fp7occfile"))  { fprintf(ofp, "# saving filter P7 expected occupancy values to file: %s\n", esl_opt_GetString(go, "--fp7occfile")); }

  if (esl_opt_IsUsed(go, "--ctarget"))     { fprintf(ofp, "# building >1 CMs from each MSA; target num CMs:      %d\n", esl_opt_GetInteger(go, "--ctarget")); }
  if (esl_opt_IsUsed(go, "--cmaxid"))      { fprintf(ofp, "# building >1 CMs from each MSA; max id b/t clusters: %g\n", esl_opt_GetReal(go, "--cmaxid")); }
  if (esl_opt_IsUsed(go, "--call"))        { fprintf(ofp, "# building a CM from each sequence in each MSA:       yes\n"); }
  if (esl_opt_IsUsed(go, "--corig"))       { fprintf(ofp, "# appending original CM to cluster CMs:               yes\n"); }
  if (esl_opt_IsUsed(go, "--cdump"))       { fprintf(ofp, "# writing training alns for each cluster CM to file:  %s\n", esl_opt_GetString(go, "--cdump")); }

  if (esl_opt_IsUsed(go, "--pbegin"))      { fprintf(ofp, "# aggregate probability of local begin:               %g\n", esl_opt_GetReal(go, "--pbegin")); }
  if (esl_opt_IsUsed(go, "--pend"))        { fprintf(ofp, "# aggregate probability of local end:                 %g\n", esl_opt_GetReal(go, "--pend")); }
  if (esl_opt_IsUsed(go, "--pebegin"))     { fprintf(ofp, "# set all local begins as equiprobable:               yes\n"); }
  if (esl_opt_IsUsed(go, "--pfend"))       { fprintf(ofp, "# set all local end probs to:                         %g\n", esl_opt_GetReal(go, "--pfend")); }

#ifdef HMMER_THREADS
  if (esl_opt_IsUsed(go, "--cpu"))        { fprintf(ofp, "# number of worker threads:                           %d\n", esl_opt_GetInteger(go, "--cpu")); }
#endif
   fprintf(ofp, "# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -\n");

   return;
 }

 /* init_cfg()
  * Already set:
  *    cfg->cmfile  - command line arg 1
  *    cfg->alifile - command line arg 2
  *    cfg->fmt     - format of alignment file
  * Sets: 
  *    cfg->afp     - open alignment file                
  *    cfg->abc     - digital alphabet
  *    cfg->cmoutfp - output file for CM
  *    cfg->null    - NULL model, used for all models
  *    cfg->pri     - prior, used for all models
  *    cfg->fullmat - RIBOSUM matrix used for all models (optional)
  *    cfg->cdfp    - open file to dump MSAs to (optional)
  */
 static int
 init_cfg(const ESL_GETOPTS *go, struct cfg_s *cfg, char *errbuf)
 {
   int status;

   /* Set the msafile alphabet as RNA, if it's DNA we're fine. 
    * If it's not RNA nor DNA, we can't deal with it anyway,
    * so we're hardcoded to RNA.
    */
   if((cfg->abc = esl_alphabet_Create(eslRNA)) == NULL) ESL_FAIL(eslEMEM, errbuf, "Failed to create alphabet for sequence file");

   /* open input alignment file */
   if((status = esl_msafile_Open(&(cfg->abc), cfg->alifile, NULL, cfg->fmt, NULL, &(cfg->afp))) != eslOK) { 
     esl_msafile_OpenFailure(cfg->afp, status);
   }

   /* open CM file for writing */
   if ((cfg->cmoutfp = fopen(cfg->cmfile, "w")) == NULL) ESL_FAIL(eslFAIL, errbuf, "Failed to open CM file %s for writing", cfg->cmfile);

   if (esl_opt_IsUsed(go, "-o")) { 
     cfg->ofp = fopen(esl_opt_GetString(go, "-o"), "w");
     if (cfg->ofp == NULL) ESL_FAIL(eslFAIL, errbuf, "Failed to open -o output file %s\n", esl_opt_GetString(go, "-o"));
   } 
   else cfg->ofp = stdout;

   if (cfg->postmsafile) { 
     cfg->postmsafp = fopen(cfg->postmsafile, "w");
     if (cfg->postmsafp == NULL) ESL_FAIL(eslFAIL, errbuf, "Failed to MSA resave file %s for writing", cfg->postmsafile);
   } 
   else cfg->postmsafp = NULL;

   /* Set up the priors */
   if (esl_opt_GetString(go, "--prior") != NULL) { 
     FILE *pfp;
     if ((pfp = fopen(esl_opt_GetString(go, "--prior"), "r")) == NULL) cm_Fail("Failed to open prior file %s\n", esl_opt_GetString(go, "--prior"));
     if ((cfg->pri = Prior_Read(pfp)) == NULL)     	               cm_Fail("Failed to parse prior file %s\n", esl_opt_GetString(go, "--prior"));
     fclose(pfp);
   }
   else if(esl_opt_GetBoolean(go, "--p56") || esl_opt_GetBoolean(go, "--v1p0")) { 
     cfg->pri = Prior_Default_v0p56_through_v1p02();
   }
   else { 
     /* models with 0 basepairs use the same prior as any other
      * model. Infernal 1.1 used an HMMER3-like prior for them, and
      * parameterized them as HMMs; 1.2 doesn't (brief 26_0821-182).
      * --noh3pri, which turned that off, is accepted as a no-op. */
     cfg->pri = Prior_Default();
   }

   /* Set up the null/random seq model */
   if(esl_opt_GetString(go, "--null") != NULL) /* read freqs from a file and overwrite bg->f */
     {
       if((status = CMReadNullModel(cfg->abc, esl_opt_GetString(go, "--null"), &(cfg->null))) != eslOK)
	 cm_Fail("Failure reading the null model, code: %d", status);
     }       
   else /* set up the default null model */
     {
       status = DefaultNullModel(cfg->abc, &(cfg->null)); /* default values, A,C,G,U = 0.25  */
       if(status != eslOK) cm_Fail("Failure creating the null model, code: %d", status);
     }

   /* if --rsearch was enabled, set up RIBOSUM matrix */
   if(esl_opt_GetString(go, "--rsearch") != NULL)
     {
       FILE *matfp;
       if ((matfp = MatFileOpen (esl_opt_GetString(go, "--rsearch"))) == NULL)
	 cm_Fail("Failed to open matrix file %s\n", esl_opt_GetString(go, "--rsearch"));
       if (! (cfg->fullmat = ReadMatrix(cfg->abc, matfp)))
	 cm_Fail("Failed to read matrix file %s\n", esl_opt_GetString(go, "--rsearch"));
       ribosum_calc_targets(cfg->fullmat); /* overwrite score matrix scores w/target probs */
       fclose(matfp);
     }

   /* if --corig enabled, make sure either --cmaxid, --ctarget, or --call also enabled */
   if (esl_opt_GetBoolean(go, "--corig"))
     if((! esl_opt_IsOn(go, "--ctarget")) && (! esl_opt_IsOn(go, "--cmaxid")) && (! esl_opt_IsOn(go, "--call")))
       cm_Fail("--corig only makes sense in combination with --ctarget, --cmaxid, OR --call");

   /* if --gibbs enabled, open output file for refined MSAs, and seed RNG */
   if(esl_opt_GetBoolean(go, "--gibbs"))
     {
       /* create RNG */
       cfg->r = esl_randomness_Create(esl_opt_GetInteger(go, "--seed"));
       if (cfg->r == NULL) ESL_FAIL(eslEINVAL, errbuf, "Failed to create random number generator: probably out of memory");
     }

   /* open output files */
   /* optionally, open count vector file */
   if (esl_opt_GetString(go, "--cfile") != NULL) {
     if ((cfg->cfp = fopen(esl_opt_GetString(go, "--cfile"), "w")) == NULL) 
	 ESL_FAIL(eslFAIL, errbuf, "Failed to open --cfile output file %s\n", esl_opt_GetString(go, "--cfile"));
     }
   /* optionally, open base pair info file */
   if (esl_opt_GetString(go, "--efile") != NULL) {
     if ((cfg->escfp = fopen(esl_opt_GetString(go, "--efile"), "w")) == NULL) 
	 ESL_FAIL(eslFAIL, errbuf, "Failed to open --efile output file %s\n", esl_opt_GetString(go, "--efile"));
     }
   /* optionally, open CM tabular file */
   if (esl_opt_GetString(go, "--cmtbl") != NULL) {
     if ((cfg->tblfp = fopen(esl_opt_GetString(go, "--cmtbl"), "w")) == NULL) 
	 ESL_FAIL(eslFAIL, errbuf, "Failed to open --cmtbl output file %s\n", esl_opt_GetString(go, "--cmtbl"));
     }
   /* optionally, open emit map file */
   if (esl_opt_GetString(go, "--emap") != NULL) {
     if ((cfg->efp = fopen(esl_opt_GetString(go, "--emap"), "w")) == NULL) 
	 ESL_FAIL(eslFAIL, errbuf, "Failed to open --emap output file %s\n", esl_opt_GetString(go, "--emap"));
     }
   /* optionally, open guide tree file */
   if (esl_opt_GetString(go, "--gtree") != NULL) {
     if ((cfg->gfp = fopen(esl_opt_GetString(go, "--gtree"), "w")) == NULL) 
	 ESL_FAIL(eslFAIL, errbuf, "Failed to open --gtree output file %s\n", esl_opt_GetString(go, "--gtree"));
     }
   /* optionally, open master tree file */
   if (esl_opt_GetString(go, "--gtbl") != NULL) {
     if ((cfg->gtblfp = fopen(esl_opt_GetString(go, "--gtbl"), "w")) == NULL) 
	 ESL_FAIL(eslFAIL, errbuf, "Failed to open --gtbl output file %s\n", esl_opt_GetString(go, "--gtbl"));
     }
   /* optionally, open trace file */
   if (esl_opt_GetString(go, "--tfile") != NULL) {
     if ((cfg->tfp = fopen(esl_opt_GetString(go, "--tfile"), "w")) == NULL) 
	 ESL_FAIL(eslFAIL, errbuf, "Failed to open --tfile output file %s\n", esl_opt_GetString(go, "--tfile"));
     }
   /* if --refine enabled, open output file for refined MSAs */
   if (esl_opt_GetString(go, "--refine") != NULL)
     {
       if ((cfg->refinefp = fopen(esl_opt_GetString(go, "--refine"), "w")) == NULL)
	 ESL_FAIL(eslFAIL, errbuf, "Failed to open output file %s for writing MSAs from --refine to", esl_opt_GetString(go, "--refine"));
     }
   /* optionally, open --rdump output alignment file */
   if (esl_opt_GetString(go, "--rdump") != NULL) {
     if ((cfg->rdfp = fopen(esl_opt_GetString(go, "--rdump"), "w")) == NULL) 
	 ESL_FAIL(eslFAIL, errbuf, "Failed to open --rdump output file %s\n", esl_opt_GetString(go, "--rdump"));
     }
   /* if --cdump enabled, open output file for cluster MSAs */
   if (esl_opt_GetString(go, "--cdump") != NULL)
     {
       /* check to make sure there's a reason for this option, --cmaxid, --ctarget or --call MUST also be enabled */
       if((! esl_opt_IsOn(go, "--ctarget")) && (!esl_opt_IsOn(go, "--cmaxid")) && (!esl_opt_IsOn(go, "--call")))
	 cm_Fail("--cdump only makes sense in combination with --ctarget, --cmaxid, OR --call");
       if ((cfg->cdfp = fopen(esl_opt_GetString(go, "--cdump"), "w")) == NULL)
	 cm_Fail("Failed to open output file %s for writing MSAs to", esl_opt_GetString(go, "--cdump"));
     }
   /* optionally, open occ file */
   if (esl_opt_GetString(go, "--occfile") != NULL) {
     if ((cfg->occfp = fopen(esl_opt_GetString(go, "--occfile"), "w")) == NULL) 
       ESL_FAIL(eslFAIL, errbuf, "Failed to open --occfile output file %s\n", esl_opt_GetString(go, "--occfile"));
   }
   /* optionally, open cp9occ file */
   if (esl_opt_GetString(go, "--cp9occfile") != NULL) {
     if ((cfg->cp9occfp = fopen(esl_opt_GetString(go, "--cp9occfile"), "w")) == NULL) 
       ESL_FAIL(eslFAIL, errbuf, "Failed to open --cp9occfile output file %s\n", esl_opt_GetString(go, "--cp9occfile"));
   }
   /* optionally, open fp7occ file */
   if (esl_opt_GetString(go, "--fp7occfile") != NULL) {
     if ((cfg->fp7occfp = fopen(esl_opt_GetString(go, "--fp7occfile"), "w")) == NULL) 
       ESL_FAIL(eslFAIL, errbuf, "Failed to open --fp7occfile output file %s\n", esl_opt_GetString(go, "--fp7occfile"));
   }

   if (cfg->pri     == NULL) ESL_FAIL(eslEINVAL, errbuf, "alphabet initialization failed");
   if (cfg->null    == NULL) ESL_FAIL(eslEINVAL, errbuf, "null model initialization failed");

   cfg->nali = 0;
   cfg->ncm_total = 0;
   return eslOK;
 }

 /* A work unit consists of one multiple alignment, <msa>.
  * The job is to turn it into a new CM, returned in <*ret_cm>.
  * 
  */
 static int
 process_build_workunit(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, ESL_MSA *msa, CM_t **ret_cm, Parsetree_t **ret_mtr, Parsetree_t ***ret_msa_tr)
 {
   int           status;
   uint32_t      checksum = 0;      /* checksum calculated for the input MSA. cmalign --mapali verifies against this. */
   CM_t         *cm = NULL;         /* the CM */
   char         *pknot_ss = NULL;   /* Feature B: captured pseudoknotted full-WUSS structure (alignment resolution), or NULL */

   if ((status =  check_and_clean_msa  (go, cfg, errbuf, msa, &pknot_ss))                       != eslOK) goto ERROR;
   if ((status =  esl_msa_Checksum     (msa, &checksum))                                       != eslOK) ESL_FAIL(status, errbuf, "Failed to calculate checksum"); 
   if ((status =  set_relative_weights (go, cfg, errbuf, msa))                                 != eslOK) goto ERROR;
   if(esl_opt_GetBoolean(go, "--fraggiven")) { 
     if ((status =  check_fragments    (go, cfg, errbuf, msa))                                 != eslOK) goto ERROR;
   }
   else { 
     if ((status =  mark_fragments     (go, cfg, errbuf, msa))                                 != eslOK) goto ERROR;
   }
   if ((status =  build_model          (go, cfg, errbuf, TRUE, msa, &cm, ret_mtr, ret_msa_tr)) != eslOK) goto ERROR;

   cm->checksum = checksum;
   cm->flags   |= CMH_CHKSUM;

   if ((status =  annotate                     (go, cfg, errbuf, msa, cm, pknot_ss))                   != eslOK) goto ERROR;
   if ((status =  set_model_cutoffs            (go, cfg, errbuf, msa, cm))                             != eslOK) goto ERROR;
   if ((status =  set_effective_seqnumber      (go, cfg, errbuf, msa, cm, cfg->pri))                   != eslOK) goto ERROR;
   if ((status =  parameterize                 (go, cfg, errbuf, TRUE, cm, cfg->pri, msa->nseq))       != eslOK) goto ERROR;
   if ((status =  configure_model              (go, cfg, errbuf, cm, 1))                               != eslOK) goto ERROR;
   if ((status =  set_consensus                (go, cfg, errbuf, cm))                                  != eslOK) goto ERROR;
   /* derive and calibrate the filter HMM and the HMM-only HMM (brief 26_0821-162).
    * They are derived from the CM as written, which must be in global
    * mode; a CM configured locally for --refine -l is globalized only
    * after refinement, and master() derives them then. */
   if (! (cm->flags & (CMH_LOCAL_BEGIN | CMH_LOCAL_END))) {
     if ((status =  build_and_calibrate_p7_filter(go, cfg, errbuf, cm, determine_hp7_xform(cfg, cm->hp7_alpha))) != eslOK) goto ERROR;
   }

   *ret_cm = cm;

   if (pknot_ss != NULL) free(pknot_ss);
   return eslOK;

  ERROR:
   if(cm != NULL) FreeCM(cm);
   if(pknot_ss != NULL) free(pknot_ss);
   *ret_cm = NULL;
   return status;
 }

 /* refine_msa() 
  * Refine the original (input) MSA using Expectation-Maximization or Gibbs sampling
  * by iterating over: build MSA of optimal parses, build CM from MSA,
  * until the summed scores of all parses converges.
  *
  * Note: input_msa_tr is modified, it's alignment coordinates are changed
  *       from aligned to unaligned.
  *
  */
 static int
 refine_msa(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, CM_t *init_cm, ESL_MSA *input_msa, 
	    Parsetree_t **input_msa_tr, CM_t **ret_cm, ESL_MSA **ret_msa, Parsetree_t **ret_mtr, Parsetree_t ***ret_trA, 
	    int *ret_niter)
 {
   int              status;
   float            threshold   = 0.01;
   float            delta       = 1.;
   float            oldscore    = IMPOSSIBLE;
   float            totscore    = 0.;
   int              i           = 0;
   int              iter        = 0;
   float           *sc          = NULL;
   int              nseq        = input_msa->nseq; 
   char            *msa_name    = NULL;
   CM_t            *cm          = NULL;
   ESL_MSA         *msa         = NULL;
   Parsetree_t     *mtr         = NULL;
   Parsetree_t    **trA         = NULL;
   int              max_niter   = 200;  /* maximum number of iterations */
   ESL_SQ_BLOCK    *sq_block    = NULL;
   ESL_SQ          *tmp_sqp     = NULL; /* pointer to a sequence, don't free the actual sequence */
   ESL_SQ         **tmp_sqpA    = NULL; /* array of pointers to ESL_SQ's, don't free individual sequences */
   Parsetree_t    **tmp_trpA    = NULL; /* array of pointers to parsetrees, don't free individual parsetrees */
   CM_ALNDATA     **dataA       = NULL; /* alignment data filled in AlignSequenceBlock(): parsetrees, scores, etc. */
   int              v, nd;              /* state and node counters, only used if -l */
   int              do_trunc    = esl_opt_GetBoolean(go, "--notrunc") ? FALSE : TRUE;

   /* check contract */
   if(input_msa       == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "refine_msa(), input_msa passed in as NULL");
   if(input_msa->name == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "refine_msa(), input_msa must have a name");
   if(init_cm         == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "refine_msa(), init_cm passed in as NULL");
   if(ret_cm          == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "refine_msa(), ret_cm is NULL");
   if(ret_mtr         == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "refine_msa(), ret_mtr is NULL");
   if(ret_trA         == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "refine_msa(), ret_trA is NULL");

   /* copy input MSA's name, we'll copy it to the MSA we create at each iteration */
   if((status = esl_strdup(input_msa->name, -1, &(msa_name))) != eslOK) ESL_FAIL(eslEINCOMPAT, errbuf, "Memory allocation error.");

   ESL_ALLOC(sc, sizeof(float) * nseq);
   esl_vec_FSet(sc, nseq, 0.);

   /* create a ESL_SQ_BLOCK of the sequences in the input MSA */
   sq_block = esl_sq_CreateDigitalBlock(nseq, input_msa->abc);
   sq_block->first_seqidx = 0;
   for(i = 0; i < nseq; i++) { 
     tmp_sqp = sq_block->list + i;
     if(input_msa->ss && input_msa->ss[i]) ESL_ALLOC(tmp_sqp->ss, sizeof(char) * tmp_sqp->salloc); 
     esl_sq_GetFromMSA(input_msa, i, tmp_sqp);
     sq_block->count++;
   }

   /* allocate lists of pointers to sequences and parsetrees */
   ESL_ALLOC(tmp_sqpA, sizeof(ESL_SQ *)      * nseq);
   ESL_ALLOC(tmp_trpA, sizeof(Parsetree_t *) * nseq);

   /* determine scores of implicit parsetrees of input MSA seqs to initial CM */
   convert_parsetrees_to_unaln_coords(input_msa_tr, input_msa);
   for(i = 0; i < nseq; i++) { 
     tmp_sqp = sq_block->list + i;
     if((status = ParsetreeScore(init_cm, NULL, errbuf, input_msa_tr[i], tmp_sqp->dsq, FALSE, &(sc[i]), NULL, NULL, NULL, NULL)) != eslOK) return status;
   }
   oldscore = esl_vec_FSum(sc, nseq);

   /* print header for tabular output */
   print_refine_column_headings(go, cfg);
   /* Only print initial score (parsetree scores) if we're not doing
    * truncated alignment (--notrunc enabled). If we are doing
    * truncated alignment the parsetree scores will be far higher than
    * the scores after the first iteration of truncated realignment
    * since we'll use truncation penalties for those. This is a sloppy
    * fix. What we should do is determine the most likely *truncated*
    * parsetree when we convert the alignment to parsetrees, but we
    * don't do that yet.
    */
   if(! do_trunc) { 
     fprintf(cfg->ofp, "  %5d %13.2f %10s\n", iter, oldscore, "-");
   }
   /* print initial alignment to --rdump file, if --rdump was enabled */
   if(cfg->rdfp != NULL) { 
     if((status = esl_msafile_Write(cfg->rdfp, input_msa, eslMSAFILE_STOCKHOLM)) != eslOK) {
       ESL_FAIL(status, errbuf, "refine_msa(), esl_msafile_Write() call failed.");
     }
   }

   while(iter <= max_niter)
     {
       iter++;
       if(iter == 1) { 
	 cm = init_cm; 
	 msa = input_msa; 
       }

       /* 1. cm -> parsetrees */
       if((status = DispatchSqBlockAlignment(cm, errbuf, sq_block, esl_opt_GetReal(go, "--mxsize"), NULL, NULL, cfg->r, &dataA)) != eslOK) return status;

       /* sum parse scores and check for convergence */
       totscore = 0.;
       for(i = 0; i < nseq; i++) totscore += dataA[i]->sc;
       delta    = (totscore - oldscore) / fabs(totscore);
       if(esl_opt_GetBoolean(go, "--indi")) print_refine_column_headings(go, cfg);
       if(iter > 1 || (! do_trunc)) { fprintf(cfg->ofp, "  %5d %13.2f %10.3f\n", iter, totscore, delta); }
       else                         { fprintf(cfg->ofp, "  %5d %13.2f %10s\n",   iter, totscore, "-"); }
       if(delta <= threshold && delta > (-1. * eslSMALLX1)) { 
	 for(i = 0; i < nseq; i++) cm_alndata_Destroy(dataA[i], FALSE); /* FALSE: don't free sequences, ESL_SQ_BLOCK still points at them */
	 free(dataA);
	 break; /* break out of loop before max number of iterations are reached */
       }
       oldscore = totscore;

       /* 2. parsetrees -> msa */
       if( iter > 1) esl_msa_Destroy(msa);
       msa = NULL; /* even if iter == 1; we set msa to NULL, so we don't klobber input_msa */
       /* get list of pointers to sq's, parsetrees in dataA, to pass to Parsetrees2Alignment() */
       for(i = 0; i < nseq; i++) { tmp_sqpA[i] = dataA[i]->sq; tmp_trpA[i] = dataA[i]->tr; } 
       if((status = Parsetrees2Alignment(cm, errbuf, cm->abc, tmp_sqpA, NULL, tmp_trpA, NULL, nseq, NULL, NULL, 
                                         /*do_full=*/     TRUE,  /* we want all match columns */
                                         /*do_matchonly=*/FALSE, /* we don't want ONLY match columns */
                                         /*allow_trunc=*/ esl_opt_GetBoolean(go, "--miss"), /* if --miss, mark fragments with ~ */
                                         &msa)) != eslOK) 
	 ESL_FAIL(status, errbuf, "refine_msa(), Parsetrees2Alignment() call failed.");
       if((status = esl_strdup(msa_name, -1, &(msa->name))) != eslOK) ESL_FAIL(status, errbuf, "refine_msa(), esl_strdup() call failed.");
       esl_msa_Digitize(cm->abc, msa, NULL);

       /* print intermediate alignment to --rdump file, if --rdump was enabled */
       if(cfg->rdfp != NULL) {
	 if((status = esl_msafile_Write(cfg->rdfp, msa, eslMSAFILE_STOCKHOLM)) != eslOK) 
	   ESL_FAIL(status, errbuf, "refine_msa(), esl_msafile_Write() call failed.");
       }
       /* 3. msa -> cm */
       if(iter > 1) { /* free previous iterations cm, mtr and tr */
	 FreeCM(cm);
	 FreeParsetree(mtr);
	 for(i = 0; i < nseq; i++) FreeParsetree(trA[i]);
         free(trA);
       }
       cm  = NULL; /* even if iter == 1; we set cm to NULL, so we don't klobber init_cm */
       mtr = NULL;
       trA = NULL;
       for(i = 0; i < nseq; i++) cm_alndata_Destroy(dataA[i], FALSE); /* FALSE: don't free sequences, ESL_SQ_BLOCK still points at them */
       free(dataA);
       if ((status = process_build_workunit(go, cfg, errbuf, msa, &cm, &mtr, &trA))  != eslOK) cm_Fail(errbuf);
     }

   /* write out final alignment to --refine output file */
   if((status = esl_msafile_Write(cfg->refinefp, msa, eslMSAFILE_STOCKHOLM)) != eslOK) 
     ESL_FAIL(status, errbuf, "refine_msa(), esl_msafile_Write() call failed.");

   /* If the model is local (-l was used), then we need to convert it
    * to global before we return, because we can only output CMs in
    * global mode. This is the one and only place in Infernal where we
    * go from local back to global.  This is purposefully not done
    * elsewhere for safety, as part of the rule that a model can only
    * be 'configured' a single time. (If we converted back to global
    * this would be in a sense reconfiguring). But here we allow it
    * since otherwise we couldn't allow -l with the --refine
    * option. It's purposefully hard-coded here, and not a function,
    * because we don't want to encourage this sort of thing.
    */
   if(cm->flags & CMH_LOCAL_BEGIN) { /* local begins on */
     if(cm->root_trans == NULL) ESL_FAIL(eslFAIL, errbuf, "trying to globalize model but cm->root_trans is NULL..."); 
     for (v = 0; v < cm->M; v++)       cm->begin[v] = 0.;
     for (v = 0; v < cm->cnum[0]; v++) cm->t[0][v] = cm->root_trans[v];
     cm->flags &= ~CMH_LOCAL_BEGIN; /* drop the local begin flag */
   }
   if(cm->flags & CMH_LOCAL_END) { /* local ends on */
     for (v = 0; v < cm->M; v++) cm->end[v] = 0.;
     /* now, renormalize transitions */
     for (nd = 1; nd < cm->nodes; nd++) {
       if ((cm->ndtype[nd] == MATP_nd || cm->ndtype[nd] == MATL_nd ||
	    cm->ndtype[nd] == MATR_nd || cm->ndtype[nd] == BEGL_nd ||
	    cm->ndtype[nd] == BEGR_nd) && 
	   cm->ndtype[nd+1] != END_nd)
	 {
	   v = cm->nodemap[nd];
	   esl_vec_FNorm(cm->t[v], cm->cnum[v]);
	 }
     }
     /* note: we don't have to worry about globalizing the CP9, it won't be output to the CM file*/
     cm->flags &= ~CMH_LOCAL_END; /* turn off local ends flag */
     cm->flags &= ~CMH_BITS; /* local end changes invalidate log odds scores */
     CMLogoddsify(cm); /* recalculates log odds scores */
   }
   /* end of globalization of model */

   *ret_cm  = cm; 
   *ret_msa = msa;
   *ret_trA = trA;
   *ret_mtr = mtr;
   *ret_niter = iter;

   /* clean up */
   if(sq_block != NULL) esl_sq_DestroyBlock(sq_block);
   free(sc);
   free(msa_name);
   free(tmp_trpA);
   free(tmp_sqpA);

   return eslOK;

  ERROR:
   /* no cleanup, we die */
   cm_Fail("in refine_msa(), error, status: %d\n", status);
   return status; /* NEVERREACHED */
 }


 /* Function: print_column_headings()
  * Date:     EPN, Fri Feb 29 10:08:25 2008
  *
  * Purpose:  Print column headings for tabular output to output file (stdout unless -o). 
  *
  * Returns:  eslOK on success
  */
 static int
 print_column_headings(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf)
 {
   fprintf(cfg->ofp, "# %-6s %-20s %8s %8s %6s %5s %4s %4s %11s %6s\n",       "",       "",                     "",         "",         "",       "",      "",    "",      "rel entropy", "");
   fprintf(cfg->ofp, "# %-6s %-20s %8s %8s %6s %5s %4s %4s %11s %6s\n",       "",       "",                     "",         "",         "",       "",      "",    "",      "-----------", "");
   fprintf(cfg->ofp, "# %-6s %-20s %8s %8s %6s %5s %4s %4s %5s %5s %6s %s\n", "idx",    "name",                 "nseq",     "eff_nseq", "alen",   "clen",  "bps", "bifs",  "CM",    "HMM",   "avgpad", "description");
   fprintf(cfg->ofp, "# %-6s %-20s %8s %8s %6s %5s %4s %4s %5s %5s %6s %s\n", "------", "--------------------", "--------", "--------", "------", "-----", "----", "----", "-----", "-----", "------", "-----------");

   return eslOK;
 }

 static int
 output_result(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, int msaidx, int cmidx, ESL_MSA *msa, CM_t *cm, Parsetree_t *mtr, Parsetree_t **tr)
 {
   int status;
   int i;
   float sc, struct_sc;

   if(msaidx == 1 && cmidx == 1) { 
     if((status = print_column_headings(go, cfg, errbuf)) != eslOK) return status;
   }

   if ((status = cm_Validate(cm, 0.0001, errbuf)) != eslOK) return status;

   /* Compute per-HMM-node p7 band pads and embed in CM file, only with --p7pad.
    * Pads are opt-in: they cost O(M^2) memory (~44 GB at CLEN 30K), and the
    * only default reader is cmalign's kmerchain banding above CLEN 4000, which
    * uses a uniform --p7padplus pad without them (briefs 26_0821-155/26_0821-156).
    * --no-p7pad is still accepted, as a no-op, for existing scripts.
    */
   float avgpad = -1.0;
   int   max_pad = 0;
   if (esl_opt_GetBoolean(go, "--p7pad")) {
     ESL_STOPWATCH *w_pad = NULL;
     if (cfg->be_verbose) {
       w_pad = esl_stopwatch_Create();
       esl_stopwatch_Start(w_pad);
       fprintf(cfg->ofp, "%-40s ... ", "Computing p7 per-node band pads");
       fflush(cfg->ofp);
     }

#ifdef HMMER_THREADS
     int pad_ncpu = ESL_MIN(esl_opt_GetInteger(go, "--p7pad-cpu"), esl_threads_GetCPUCount());
#else
     int pad_ncpu = 0;
#endif
     if (pad_ncpu > esl_opt_GetInteger(go, "--p7pad-N")) pad_ncpu = esl_opt_GetInteger(go, "--p7pad-N");
     ESL_RANDOMNESS *pad_r = esl_randomness_Create((uint32_t) esl_opt_GetInteger(go, "--p7pad-seed"));
     if (pad_r == NULL) ESL_FAIL(eslEMEM, errbuf, "Failed to allocate RNG for p7 pad computation");
     status = cm_ComputeP7CMNodePad(cm,
				  pad_r,
				  esl_opt_GetInteger(go, "--p7pad-N"),
				  esl_opt_GetReal(go,    "--p7pad-q"),
				  pad_ncpu,
				  errbuf);
     esl_randomness_Destroy(pad_r);
     if (status != eslOK) return status;

     /* Summary stats for output line and verbose output. */
     {
       int    k;
       int    sum = 0;
       for (k = 1; k <= cm->p7_cm_nodepad_M; k++) {
	 sum += cm->p7_cm_nodepad[k];
	 if (cm->p7_cm_nodepad[k] > max_pad) max_pad = cm->p7_cm_nodepad[k];
       }
       avgpad = (cm->p7_cm_nodepad_M > 0) ? (float) sum / (float) cm->p7_cm_nodepad_M : 0.0;
     }

     if (cfg->be_verbose) {
       fprintf(cfg->ofp, "done.  ");
       esl_stopwatch_Stop(w_pad);
       esl_stopwatch_Display(cfg->ofp, w_pad, "CPU time: ");
       fprintf(cfg->ofp, "%-40s %5.1f\n", "  avg p7 pad width", avgpad);
       fprintf(cfg->ofp, "%-40s %5d\n",   "  max p7 pad width", max_pad);
     }
     if (w_pad != NULL) esl_stopwatch_Destroy(w_pad);
   }

   /* Automatic E-value calibration (fastcal) was trained only on default
    * cmbuild construction. Non-default local-begin/end probabilities
    * (--pbegin/--pebegin/--pend/--pfend) or a custom null model (--null) take
    * fastcal out of its trained domain, where it can emit silently wrong
    * E-value parameters. For these flags, skip fastcal entirely and write a
    * CM with NO E-value statistics; the user must run cmcalibrate before
    * searching (the classic build->calibrate->search workflow). Skipping
    * cm_FastCalibrate() leaves CMH_EXPTAIL_STATS unset, so cm_file_WriteASCII
    * emits no ECM lines.
    */
   int no_evalue = NOEV_NONE; /* fastcal skipped for an entropy-modified build? (brief 26_0823-031) */
   int no_glocal = NOGL_NONE; /* glocal modes withheld? (brief 26_0823-043) */
   int has_ere;
   int use_ere   = FALSE;     /* fastcal's ere predictor, not the default one? */
   int nondefault_construct =
        esl_opt_IsUsed(go, "--pbegin")  || esl_opt_IsUsed(go, "--pebegin") ||
        esl_opt_IsUsed(go, "--pend")    || esl_opt_IsUsed(go, "--pfend")   ||
        esl_opt_IsUsed(go, "--null");
   if (nondefault_construct) {
     fprintf(cfg->ofp, "# WARNING: this CM was built with a non-default local-begin/end or null model\n");
     fprintf(cfg->ofp, "# (--pbegin/--pebegin/--pend/--pfend/--null). Automatic E-value calibration does\n");
     fprintf(cfg->ofp, "# not support this construction, so NO E-value statistics were written.\n");
     fprintf(cfg->ofp, "# Run 'cmcalibrate' on this CM before using cmsearch/cmscan\n");
     fprintf(cfg->ofp, "# (use 'cmcalibrate --nonull3' if you will search with --nonull3).\n");
     fflush(cfg->ofp);
     /* Reported in cmbuild's output only (stdout or -o): stderr carries
      * errors only (brief 26_0821-135). */
   }
   else {
     if (g_lowre.emod < 0) ESL_FAIL(eslEINCONCEIVABLE, errbuf, "internal error: CM %s was not classified for E-value prediction", cm->name);
     /* Entropy-modified builds fastcal can't predict (brief
      * 26_0823-031): --eforce at an unreachable --ere target (eff seq #
      * pegged at its maximum; glocal E-values can be off by thousands
      * of bits, brief 26_0823-007), and models the ere predictor has
      * no cells for in any mode (0-bp CMs with clen > 300 today),
      * which would get the default-build predictor in every mode. A
      * class with cells for only some modes (e.g. huge structured CMs,
      * no glocal cells) still falls back to it per mode, by design
      * (brief 26_0422-107). Like the
      * non-default construction above, they get NO E-value statistics,
      * in any mode, and output_no_evalue_note() says why. (A CM file
      * may omit some modes' lines: for models whose glocal predictions
      * alone are unreliable, cmbuild writes the local ones only; see
      * nogl_reason_e.) */
     /* An entropy-modified CM whose relative entropy is BELOW the
      * default target (its eff seq # ended below the default solve's:
      * --eset below the default, --ere below the default target) gets
      * the default predictor: the ere predictor was trained only on
      * raised ones, and was the less accurate of the two on lowered
      * --eset builds in local modes (brief 26_0823-033) [EPN 2026-12-07]
      * (brief 26_0823-041). This is the relative-entropy split the
      * filter's lower-entropy predictor uses too. Medlarge CMs among
      * them get the default ridges, not the composition-blend predictor
      * (g_fastcal_lowered; brief 26_0823-041). */
     use_ere = (g_lowre.emod && g_lowre.relent >= g_lowre.target) ? TRUE : FALSE;
     /* Two more builds fastcal can't predict (brief 26_0823-041): an
      * --ere target missed at an --emaxseq cap more than ESET_RATIO_MAX
      * times the default eff seq # (pegged there, like an unreachable
      * --eforce build at its maximum) [EPN 2026-12-14], and an --eset
      * outside the range of ratios to the default eff seq # that its
      * E-values were measured at. */
     if (g_ere.outcome == ERE_UNREACHABLE) no_evalue = NOEV_ERE_UNREACHABLE;
     else if (g_ere.outcome == ERE_SHORT && g_ere.default_effn > 0. && cm->eff_nseq / g_ere.default_effn > ESET_RATIO_MAX) no_evalue = NOEV_EMAXSEQ_MAX;
     else if (g_eset.ratio >= 0. && (g_eset.ratio < ESET_RATIO_MIN || g_eset.ratio > ESET_RATIO_MAX)) no_evalue = NOEV_ESET_RANGE;
     else if (use_ere) {
       if ((status = cm_FastCalibrate_HasErePredictor(cm, &has_ere)) != eslOK) ESL_FAIL(status, errbuf, "failed to load the E-value prediction models");
       if (! has_ere) no_evalue = NOEV_NO_ERE_CELLS;
     }
   }
   if (! nondefault_construct && no_evalue == NOEV_NONE) {
     /* Choose fastcal's predictor from the model, not the command line
      * (brief 26_0823-031): an entropy-modified CM (--ere, --enone,
      * --eset or --eforce moved its eff seq # off the default solve's)
      * is off the default relative-entropy operating point the C0
      * predictor was fit at, and gets the ere predictor; a default-like
      * CM gets C0, whatever options were typed (e.g. --ere 0.59, a
      * below-floor --ere, or an --enone that changed nothing). The
      * decision is cm_IsEntropyModified() of the CM as written, the
      * same one that chose its filter's E-value predictor in
      * build_and_calibrate_p7_filter(). */
     ESL_STOPWATCH *w_fc = NULL;
     g_fastcal_ere_mode = use_ere ? 1 : 0;
     g_fastcal_lowered  = (g_lowre.emod && ! use_ere) ? 1 : 0;
#ifdef HMMER_THREADS
     g_fastcal_ncpus = ESL_MIN(esl_opt_GetInteger(go, "--cpu"), esl_threads_GetCPUCount());
#endif
     if (cfg->be_verbose) {
       w_fc = esl_stopwatch_Create();
       esl_stopwatch_Start(w_fc);
       fprintf(cfg->ofp, "%-40s ... ", "Predicting E-value parameters");
       fflush(cfg->ofp);
     }
     if ((status = cm_FastCalibrate(cm)) != eslOK) ESL_FAIL(status, errbuf, "cm_FastCalibrate failed");
     if (cfg->be_verbose) {
       double sim_cpu, sim_wall;
       fprintf(cfg->ofp, "done.  ");
       esl_stopwatch_Stop(w_fc);
       esl_stopwatch_Display(cfg->ofp, w_fc, "CPU time: ");
       cm_FastCalibrate_LastSimSeconds(&sim_cpu, &sim_wall);
       fprintf(cfg->ofp, "%-40s %.2f s CPU, %.2f s elapsed\n", "  filter HMM simulation", sim_cpu, sim_wall);
       esl_stopwatch_Destroy(w_fc);
     }

     /* Withhold the glocal modes where fastcal's glocal predictions are
      * unreliable but its local ones aren't, in both sets (brief
      * 26_0823-043; decided 2026-12-07 for --eset, 2026-12-10 for long
      * 0-bp models). cmsearch/cmscan refuse a search that needs a
      * missing mode, naming it; output_withheld_note() says why. */
     if      (g_eset.ratio >= ESET_GLOCAL_RATIO_MIN)                                       no_glocal = NOGL_ESET;
     else if (CMCountNodetype(cm, MATP_nd) == 0 && cm->clen >= NOSS_GLOCAL_CLEN_MIN)       no_glocal = NOGL_NOSS_LONG;
     if (no_glocal != NOGL_NONE) {
       int evset;
       for (evset = 0; evset < CM_EVSET_N; evset++) {
         if ((status = cm_ExpRemoveMode(cm, evset, EXP_CM_GC)) != eslOK) ESL_FAIL(status, errbuf, "failed to remove glocal E-value parameters");
         if ((status = cm_ExpRemoveMode(cm, evset, EXP_CM_GI)) != eslOK) ESL_FAIL(status, errbuf, "failed to remove glocal E-value parameters");
       }
     }
   }
   if ((status = cm_file_WriteASCII(cfg->cmoutfp, -1, cm)) != eslOK) ESL_FAIL(status, errbuf, "CM save failed");

   if ((status = output_ere_outcome(go, cfg, msa, cm)) != eslOK) return status;
   if ((status = output_lowre_note(cfg, cm))            != eslOK) return status;
   if ((status = output_no_evalue_note(go, cfg, cm, no_evalue)) != eslOK) return status;
   if (! nondefault_construct && no_evalue == NOEV_NONE && g_lowre.emod) {
     if ((status = output_eset_note(go, cfg, cm, no_glocal)) != eslOK) return status;
   }
   if ((status = output_withheld_note(go, cfg, cm, no_glocal))  != eslOK) return status;

   if (avgpad >= 0.0) {
     fprintf(cfg->ofp, "%8d %-20s %8d %8.2f %6" PRId64 " %5d %4d %4d %5.3f %5.3f %6.1f %s\n",
	     cmidx,
	     cm->name,
	     msa->nseq,
	     cm->eff_nseq,
	     msa->alen,
	     cm->clen,
	     CMCountStatetype(cm, MP_st),
	     CMCountStatetype(cm, B_st),
	     cm_MeanMatchRelativeEntropy(cm),
	     cp9_MeanMatchRelativeEntropy(cm->cp9),
	     avgpad,
	     (msa->desc) ? msa->desc : "");
   }
   else {
     fprintf(cfg->ofp, "%8d %-20s %8d %8.2f %6" PRId64 " %5d %4d %4d %5.3f %5.3f %6s %s\n",
	     cmidx,
	     cm->name,
	     msa->nseq,
	     cm->eff_nseq,
	     msa->alen,
	     cm->clen,
	     CMCountStatetype(cm, MP_st),
	     CMCountStatetype(cm, B_st),
	     cm_MeanMatchRelativeEntropy(cm),
	     cp9_MeanMatchRelativeEntropy(cm->cp9),
	     "-",
	     (msa->desc) ? msa->desc : "");
   }


   /* dump optional info to files: */
   if(cfg->tblfp != NULL) PrintCM(cfg->tblfp, cm); /* tabular description of CM topology */
   /* emit map */
   if(cfg->efp != NULL) {
     CMEmitMap_t *emap;
     emap = CreateEmitMap(cm);
     DumpEmitMap(cfg->efp, emap, cm);
     FreeEmitMap(emap);
   }
   /* save tabular description of guide tree topology, if nec */
   if(cfg->gtblfp != NULL) PrintParsetree(cfg->gtblfp, mtr);  
   /* save tree description of guide tree topology, if nec */
   if(cfg->gfp    != NULL) MasterTraceDisplay(cfg->gfp, mtr, cm);
   /* save base pair info, if nec */
   if(cfg->escfp   != NULL) if((status = dump_emission_info(cfg->escfp, cm, errbuf)) != eslOK) return status;
   /* save CM occ values, if nec */
   if(cfg->occfp != NULL) dump_cm_occupancy_values(cfg->occfp, cm);  
   /* save cp9 occ values, if nec */
   if(cfg->cp9occfp != NULL) dump_cp9_occupancy_values(cfg->cp9occfp, cm->name, cm->cp9);
   /* save fp7 occ values, if nec */
   if(cfg->fp7occfp != NULL) dump_fp7_occupancy_values(cfg->fp7occfp, cm->name, cm->fp7);

   /* save parsetrees if nec */
   if(cfg->tfp != NULL) { 
     for (i = 0; i < msa->nseq; i++) { 
       fprintf(cfg->tfp, ">%s\n", msa->sqname[i]);

       if((status = ParsetreeScore(cm, NULL, errbuf, tr[i], msa->ax[i], FALSE, &sc, &struct_sc, NULL, NULL, NULL)) != eslOK) return status;
       fprintf(cfg->tfp, "  %16s %.2f bits\n", "SCORE:", sc);
       fprintf(cfg->tfp, "  %16s %.2f bits\n", "STRUCTURE SCORE:", struct_sc);
       ParsetreeDump(cfg->tfp, tr[i], cm, msa->ax[i]);
       fprintf(cfg->tfp, "//\n");
     }
   }

   /* Finally, output processed MSA, if nec (-O used). This will have
    * WT and RF annotation.
    */
   if (cfg->postmsafp != NULL && msa != NULL) {
     ESL_SQ **sq       = NULL;
     ESL_MSA *omsa     = NULL;
     int     *a2ua_map = NULL;
     int      apos, uapos, x;  

     ESL_ALLOC(sq, sizeof(ESL_SQ *)  * msa->nseq); 
     ESL_ALLOC(a2ua_map, sizeof(int) * (msa->alen+1));
     for(i = 0; i < msa->nseq; i++) { 
       if((status = esl_sq_FetchFromMSA(msa, i, &(sq[i]))) != eslOK) ESL_FAIL(status, errbuf, "problem creating -O output alignment, probably out of memory");
     }

     /* for each sequence, convert aligned coordinates in each parsetree to unaligned coordinates */
     for(i = 0; i < msa->nseq; i++) { 
       /* create a2ua_map: map of aligned positions to unaligned positions, 
	* 1..alen; a2ua_map[x] = 0, if alignment position x is a gap in sequence i 
	*/
       esl_vec_ISet(a2ua_map, msa->alen+1, 0);
       uapos = 1;
       for(apos = 1; apos <= msa->alen; apos++) { 
	 if(esl_abc_XIsResidue(msa->abc, msa->ax[i][apos])) a2ua_map[apos] = uapos++;
       }
       /* use a2ua_map to update parsetree coordinates, so Parsetrees2Alignment() will work properly */
       for(x = 0; x < tr[i]->n; x++) { 
	 if(tr[i]->emitl[x] != -1) tr[i]->emitl[x] = a2ua_map[tr[i]->emitl[x]];
	 if(tr[i]->emitr[x] != -1) tr[i]->emitr[x] = a2ua_map[tr[i]->emitr[x]];
       }
     }
     if((status = Parsetrees2Alignment(cm, errbuf, cm->abc, sq, msa->wgt, tr, NULL, msa->nseq, NULL, NULL, 
                                       /*do_full=*/TRUE, 
                                       /*do_matchonly=*/FALSE, 
                                       /*allow_trunc=*/TRUE,
                                       &omsa)) != eslOK) return status;
     /* Transfer information from old MSA to new */
     esl_msa_SetName     (omsa, msa->name, -1);
     esl_msa_SetDesc     (omsa, msa->desc, -1);
     esl_msa_SetAccession(omsa, msa->acc,  -1);
     esl_msafile_Write(cfg->postmsafp, omsa, eslMSAFILE_STOCKHOLM);

     esl_msa_Destroy(omsa);
     for(i = 0; i < msa->nseq; i++) esl_sq_Destroy(sq[i]);
     free(sq);
     free(a2ua_map);
   } 

   return eslOK;

  ERROR: 
   cm_Fail("in output_result(), out of memory");
   return status; /* NEVERREACHED */
 }

 /* check_and_clean_msa
  * Ensure we can build a CM from the MSA.
  * This requires it has a name.
  */
 static int
 check_and_clean_msa(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, ESL_MSA *msa, char **ret_pknot_ss)
 {
   int status;
   ESL_STOPWATCH *w = NULL;

   if (ret_pknot_ss != NULL) *ret_pknot_ss = NULL;

   if (cfg->be_verbose) {
     w = esl_stopwatch_Create();
     esl_stopwatch_Start(w);
     fprintf(cfg->ofp, "%-40s ... ", "Checking MSA");  
     fflush(cfg->ofp); 
   }

   if (esl_opt_GetBoolean(go, "--hand") && msa->rf == NULL)      ESL_FAIL(eslFAIL, errbuf, "--hand used, but alignment #%d has no reference coord annotation", cfg->nali);

   /* --sscons <tag>: use the #=GC <tag> annotation line as the consensus structure,
    * instead of the default #=GC SS_cons. The Stockholm parser stores SS_cons in
    * msa->ss_cons and every other #=GC line in the generic msa->gc[]/gc_tag[] store, so
    * we find <tag> there and copy it into msa->ss_cons before the existing structure
    * cleaning/validation below runs. Everything downstream is identical to the default.
    * (--sscons SS_cons is a no-op: that line already is msa->ss_cons.) Easel has no GC
    * accessor in this version, so we scan gc_tag[] by hand. */
   if (esl_opt_IsOn(go, "--sscons")) {
     char *sstag = esl_opt_GetString(go, "--sscons");
     if (strcmp(sstag, "SS_cons") != 0) {
       int gc_idx = -1;
       int g;
       for (g = 0; g < msa->ngc; g++) { if (strcmp(msa->gc_tag[g], sstag) == 0) { gc_idx = g; break; } }
       if (gc_idx == -1)                                  ESL_FAIL(eslFAIL, errbuf, "--sscons %s used, but alignment #%d has no #=GC %s annotation", sstag, cfg->nali, sstag);
       if (strlen(msa->gc[gc_idx]) != (size_t) msa->alen) ESL_FAIL(eslFAIL, errbuf, "--sscons %s used, but #=GC %s in alignment #%d is length %d, not alignment length %d", sstag, sstag, cfg->nali, (int) strlen(msa->gc[gc_idx]), (int) msa->alen);
       if (msa->ss_cons != NULL) free(msa->ss_cons);
       if ((status = esl_strdup(msa->gc[gc_idx], -1, &(msa->ss_cons))) != eslOK) goto ERROR;
     }
   }

   if (esl_opt_GetBoolean(go, "--noss")) { /* --noss: if SS_cons exists, strip all BPs from it; if it doesn't create it with zero bps */
     if(msa->ss_cons == NULL) { ESL_ALLOC(msa->ss_cons, sizeof(char) * (msa->alen+1)); msa->ss_cons[msa->alen] = '\0'; }
     memset(msa->ss_cons,  '.', msa->alen);
   }
   if (msa->ss_cons == NULL)                                     ESL_FAIL(eslFAIL, errbuf, "Alignment #%d has no consensus structure annotation, and --noss not used.", cfg->nali);

   /* Feature B: capture pseudoknots from the effective consensus structure BEFORE
    * clean_cs() strips them (clean_cs replaces every alpha pknot char with '.').
    * esl_wuss_full() locks the nested/pknot partition to the input architecture and
    * preserves the input pknot letters; annotate() later projects this onto consensus
    * columns and canonicalizes the letters. No alpha chars => no pseudoknots => leave
    * *ret_pknot_ss NULL (pknot-free families stay byte-identical to old behavior). If
    * the structure is malformed esl_wuss_full() fails; we just don't carry pknots and
    * let the clean_cs() call below report the real error. */
   if (ret_pknot_ss != NULL && msa->ss_cons != NULL) {
     int ai, havepk = FALSE;
     for (ai = 0; ai < msa->alen; ai++) if (isalpha((int) msa->ss_cons[ai])) { havepk = TRUE; break; }
     if (havepk) {
       char *pkss = NULL;
       ESL_ALLOC(pkss, sizeof(char) * (msa->alen+1));
       if (esl_wuss_full(msa->ss_cons, pkss) != eslOK) { free(pkss); pkss = NULL; }
       else { pkss[msa->alen] = '\0'; *ret_pknot_ss = pkss; }  /* esl_wuss_full doesn't write the \0 */
     }
   }

   if (! clean_cs(msa->ss_cons, msa->alen, (! cfg->be_verbose))) ESL_FAIL(eslFAIL, errbuf, "Failed to parse consensus structure annotation in alignment #%d", cfg->nali);

   if ( esl_opt_IsOn(go, "--rsearch")) { 
     if(msa->nseq != 1) ESL_FAIL(eslEINCOMPAT, errbuf,"with --rsearch option, all of the input alignments must have exactly 1 sequence");
     /* We can't have ambiguous bases in the MSA, only A,C,G,U will do. The reason is that rsearch_CMProbifyEmissions() expects each
      * cm->e prob vector to have exactly 1.0 count for exactly 1 singlet or base pair. If we have ambiguous residues we'll have a 
      * fraction of a count for more than one residue/base pair for some v. 
      * ribosum_MSA_resolve_degeneracies() replaces ambiguous bases with most likely compatible base */
     ribosum_MSA_resolve_degeneracies(cfg->fullmat, msa); /* cm_Fails() if some error is encountered */
   }

   /* MSA better have a name, we named it before */
   if(msa->name == NULL) ESL_FAIL(eslEINCONCEIVABLE, errbuf, "MSA is nameless, (we thought we named it...) shouldn't happen");

   if (cfg->be_verbose) { 
     fprintf(cfg->ofp, "done.  ");
     esl_stopwatch_Stop(w);
     esl_stopwatch_Display(cfg->ofp, w, "CPU time: ");
   }
   if(w != NULL) esl_stopwatch_Destroy(w);
   return eslOK;

  ERROR: 
   ESL_FAIL(status, errbuf, "out of memory");
   return status; /* NOT REACHED */
 }

 /* set_relative_weights():
  * Set msa->wgt vector, using user's choice of relative weighting algorithm.
  */
 static int
 set_relative_weights(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, ESL_MSA *msa)
 {
   ESL_STOPWATCH *w = NULL;

   if (cfg->be_verbose) {
     w = esl_stopwatch_Create();
     esl_stopwatch_Start(w);
     fprintf(cfg->ofp, "%-40s ... ", "Relative sequence weighting");  
     fflush(cfg->ofp); 
   }

   // set up the msaweight configuration, only relevant for --wpb (default)
   ESL_MSAWEIGHT_CFG *mw_cfg = esl_msaweight_cfg_Create();
   mw_cfg->ignore_rf  =  esl_opt_GetBoolean(go, "--hand") ? 0 : 1; // if --hand is used, do not ignore RF, else do

   if      (esl_opt_GetBoolean(go, "--wnone"))                  esl_vec_DSet(msa->wgt, msa->nseq, 1.);

   if      (esl_opt_GetBoolean(go, "--wnone"))                  esl_vec_DSet(msa->wgt, msa->nseq, 1.);
   else if (esl_opt_GetBoolean(go, "--wgiven"))                 ;
   else if (esl_opt_GetBoolean(go, "--wpb"))                    esl_msaweight_PB_adv(mw_cfg, msa, NULL);
   else if (esl_opt_GetBoolean(go, "--wgsc"))                   esl_msaweight_GSC(msa);
   else if (esl_opt_GetBoolean(go, "--wblosum"))                esl_msaweight_BLOSUM(msa, esl_opt_GetReal(go, "--wid"));

   if (cfg->be_verbose) { 
     fprintf(cfg->ofp, "done.  ");
     esl_stopwatch_Stop(w);
     esl_stopwatch_Display(cfg->ofp, w, "CPU time: ");
   }

   if(w      != NULL) esl_stopwatch_Destroy(w);
   if(mw_cfg != NULL) esl_msaweight_cfg_Destroy(mw_cfg);
   return eslOK;
 }

 /* check_fragments()
  * With --fraggiven, we use fragment info in the input msa instead of 
  * defining fragments based on sequence length. This function is called
  * only when --fraggiven is used, and checks that for each aligned
  * seq: 
  * - either all or no characters before the first residue are ~
  * - either all or no characters after  the final residue are ~
  * - there are no internal ~ values (after first residue but before final one)
  * 
  * Dies: if any of the 3 checks above fails
  */
 static int
 check_fragments(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, ESL_MSA *msa)
 {
   ESL_STOPWATCH *w = NULL;

   int idx; /* counter over sequences */
   int lpos, rpos; /* counter over alignment positions */
   int spos, epos; /* first/final residue for sequence */
   int lmiss, rmiss; /* number of consecutive missing data symbols at 5' and 3' ends */

   if (cfg->be_verbose) {
     w = esl_stopwatch_Create();
     esl_stopwatch_Start(w);
     fprintf(cfg->ofp, "%-40s ... ", "Checking fragments");
     fflush(cfg->ofp);
   }

   if (! (msa->flags & eslMSA_DIGITAL)) {
     cm_Fail("ERROR in check_fragments, msa is not digitized");
   }

   /* sequence should either have 0 missing (~) or
    * all ~ before first residue *and/or* all ~ after final residue
    */
   for (idx = 0; idx < msa->nseq; idx++) { 
     spos = lmiss = 0;
     if (msa->flags & eslMSA_DIGITAL) {
       for (lpos = 1; lpos <= msa->alen; lpos++) { 
         if(esl_abc_XIsResidue(msa->abc, msa->ax[idx][lpos])) { 
           spos = lpos;
           lpos = msa->alen+1; // breaks loop
         }
         else if(esl_abc_XIsMissing(msa->abc, msa->ax[idx][lpos])) { 
           lmiss++;
         }
       }
     }
     if(spos == 0) cm_Fail("Sequence %d has 0 residues", idx+1);

     epos = msa->alen+1;
     rmiss = 0;
     if (msa->flags & eslMSA_DIGITAL) {
       for (rpos = msa->alen; rpos >= 1; rpos--) { 
         if(esl_abc_XIsResidue(msa->abc, msa->ax[idx][rpos])) { 
           epos = rpos;
           rpos = 0; // breaks loop
         }
         else if(esl_abc_XIsMissing(msa->abc, msa->ax[idx][rpos])) { 
           rmiss++;
         }
       }
     }
     if(epos == (msa->alen+1)) cm_Fail("Sequence %d has 0 residues", idx+1);

     /* check if sequence is a fragment or not */
     if((lmiss > 0) && (lmiss != (spos-1))) { 
       cm_Fail("Sequence %d seems to be a fragment but first residue is position %d and it only has %d ~ at 5' end (should be %d)", idx+1, spos, lmiss, spos-1);
     }
     if((rmiss > 0) && (rmiss != (msa->alen - epos))) { 
         cm_Fail("Sequence %d seems to be a fragment but final residue is position %d and it only has %d ~ at 3' end (should be %d)", idx+1, epos, rmiss, msa->alen-epos);
     }
     /* finally make sure there's no internal ~ */
     for (lpos = spos; lpos <= epos; lpos++) { 
       if(esl_abc_XIsMissing(msa->abc, msa->ax[idx][lpos])) { 
         cm_Fail("Sequence %d has ~ at position %d, but these should only occur before first residue or after final residue", lpos);
       }
     }
   }

   if (cfg->be_verbose) { 
     fprintf(cfg->ofp, "done.  ");
     esl_stopwatch_Stop(w);
     esl_stopwatch_Display(cfg->ofp, w, "CPU time: ");
   }

   if(w != NULL) esl_stopwatch_Destroy(w);
   w = NULL;
   return eslOK;
 }

 /* mark_fragments()
  * Define fragment sequences in the MSA and replace 
  * terminal gaps with missing data symbols.
  * 
  */
 static int
 mark_fragments(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, ESL_MSA *msa)
 {
   int status;
   ESL_STOPWATCH *w = NULL;
   ESL_BITFIELD *fragassign = NULL; /* [0..i..msa->nseq-1] 1 if seq i is a fragment else 0 */
   int i;   /* counter over sequences */
   int pos; /* counter over alignment positions */

   /* variables only used if --fragnrfpos is used */
   int *matassign = NULL;            /* [1..alen] array; 0=insert col, 1=match col */
   int lpos, rpos; /* counter over alignment positions */
   int lrfpos_gap; /* number of 5'-terminal consensus gaps in current sequence */
   int rrfpos_gap; /* number of 3'-terminal consensus gaps in current sequence */

   if (cfg->be_verbose) {
     w = esl_stopwatch_Create();
     esl_stopwatch_Start(w);
     fprintf(cfg->ofp, "%-40s ... ", "Marking fragments");
     fflush(cfg->ofp);
   }

   if (! (msa->flags & eslMSA_DIGITAL)) cm_Fail("ERROR in mark_fragments() msa is not digitized");
   
  if(esl_opt_IsUsed(go, "--fragnrfpos") && esl_opt_IsUsed(go, "--hand")) { /* --fragnrfpos requires --hand (also enforced by getopts above) */
    if(msa->rf == NULL) cm_Fail("--hand used but MSA does not have RF annotation"); 
    if ((fragassign = esl_bitfield_Create(msa->nseq)) == NULL) { status = eslEMEM; goto ERROR; }
    AssignMatchColumnsForMsa(msa, errbuf, /*use_rf=*/TRUE, /*use_wts=*/FALSE, esl_opt_GetReal(go, "--symfrac"), &matassign);
    for (i = 0; i < msa->nseq; i++) { 
      lrfpos_gap = 0;
      rrfpos_gap = 0;
      for (lpos = 1; lpos <= msa->alen; lpos++) { 
        if (matassign[lpos]) { 
          if(esl_abc_XIsResidue(msa->abc, msa->ax[i][lpos])) { 
            lpos = msa->alen + 1; /* breaks loop */
          }
          else { 
            lrfpos_gap++;
          }
        }
      }
      for (rpos = msa->alen; rpos >= 1; rpos--) { 
        if (matassign[rpos]) { 
          if(esl_abc_XIsResidue(msa->abc, msa->ax[i][rpos])) { 
            rpos = 0; /* breaks loop */
          }
          else { 
            rrfpos_gap++;
          }
        }
      }
      if((lrfpos_gap > esl_opt_GetInteger(go, "--fragnrfpos")) || 
         (rrfpos_gap > esl_opt_GetInteger(go, "--fragnrfpos"))) { 
        esl_bitfield_Set(fragassign, i);
      }
    }
  } /* end of if(--fragnrfpos && --hand) */
  else { 
    /* determine fragments based on fragthresh */
    if ((status =  esl_msa_MarkFragments(msa, esl_opt_GetReal(go, "--fragthresh"), &fragassign)) != eslOK) ESL_XFAIL(status, errbuf, "Unable to mark fragments");
  }

  /* regardless of how we defined fragments, update MSA so fragments have missing data at ends */
  for (i = 0; i < msa->nseq; i++) { 
    if (esl_bitfield_IsSet(fragassign, i)) { 
      for (pos = 1; pos <= msa->alen; pos++) {
        if (esl_abc_XIsResidue(msa->abc, msa->ax[i][pos])) break;
        msa->ax[i][pos] = esl_abc_XGetMissing(msa->abc);
      }
      for (pos = msa->alen; pos >= 1; pos--) {	  
        if (esl_abc_XIsResidue(msa->abc, msa->ax[i][pos])) break;
        msa->ax[i][pos] = esl_abc_XGetMissing(msa->abc);
      }
    }
  }

  if (cfg->be_verbose) { 
    fprintf(cfg->ofp, "done.  ");
    esl_stopwatch_Stop(w);
    esl_stopwatch_Display(cfg->ofp, w, "CPU time: ");
  }

  if(w != NULL) esl_stopwatch_Destroy(w); 
  if(fragassign != NULL) esl_bitfield_Destroy(fragassign);
  if(matassign  != NULL) free(matassign);
  w = NULL;
  fragassign = NULL;
  matassign  = NULL;

  return eslOK;

 ERROR:
  if (cfg->be_verbose) { 
    fprintf(cfg->ofp, "FAILED.  ");
    esl_stopwatch_Stop(w);
    esl_stopwatch_Display(cfg->ofp, w, "CPU time: ");
  }
  if(matassign  != NULL) free(matassign);
  if(w          != NULL) esl_stopwatch_Destroy(w);
  if(fragassign != NULL) esl_bitfield_Destroy(fragassign);
  return status;
}

/* build_model():
 * Given <msa>, collect counts;
 * upon return, <*ret_cm> is newly allocated and contains
 * relative-weighted observed counts.
 * Optionally, caller can request an array of inferred parsetrees for
 * the <msa> too.
 */
static int
build_model(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, int do_print, ESL_MSA *msa, CM_t **ret_cm, Parsetree_t **ret_mtr, Parsetree_t ***ret_msa_tr)
{
  int status;
  Parsetree_t     **tr = NULL;
  Parsetree_t     *mtr = NULL;
  int idx;
  CM_t *cm;
  ESL_STOPWATCH *w = NULL;
  int use_rf;
  int use_wts;
  int* used_el = NULL;
  double **dbl_e = NULL;   /* copy of cm->e in doubles */
  int v;                   /* counter over states */
  int a;                   /* counter over symbols */

  if (cfg->be_verbose && do_print) {
    w = esl_stopwatch_Create();
    esl_stopwatch_Start(w);
    fprintf(cfg->ofp, "%-40s ... ", "Constructing model "); 
    fflush(cfg->ofp);
  }

  use_rf  = (esl_opt_GetBoolean(go, "--hand")) ? TRUE : FALSE;
  use_wts = (use_rf || esl_opt_GetBoolean(go, "--v1p0")) ? FALSE : TRUE;
  if((status = HandModelmaker(msa, errbuf, use_rf, 
                              FALSE, /* use_el: never when building a model */
                              use_wts, esl_opt_GetReal(go, "--symfrac"), &cm, &mtr)) != eslOK) return status;

  /* set the CM's null model, if rsearch mode, use the bg probs used to calc RIBOSUM */
  if( esl_opt_IsOn(go, "--rsearch")) CMSetNullModel(cm, cfg->fullmat->g); 
  else CMSetNullModel(cm, cfg->null); 

  /* if we're using RSEARCH emissions (--rsearch) set the flag */
  if(esl_opt_GetString(go, "--rsearch") != NULL) cm->flags |= CM_RSEARCHEMIT;

  /* rebalance CM */
  if(! esl_opt_GetBoolean(go, "--nobalance"))
    {
      CM_t *new = NULL;
      if((status = CMRebalance(cm, errbuf, &new)) != eslOK) return status;
      FreeCM(cm);
      cm = new;
    }

  /* get counts */
  ESL_ALLOC(tr, sizeof(Parsetree_t *) * (msa->nseq));
  /* define the used_el array as all FALSE values, this means
   * Transmogrify will never create a parsetree with an EL, even if
   * the alignment seems to imply it. This is not ideal, but
   * currently necessary. If we wanted to allow ELs that existed in
   * the MSA (e.g. if the alignment were generated by cmalign) we'd
   * probably want to ensure that no EL columns in msa->rf get
   * defined as match columns, but that requires a significant change
   * to how match/insert columns are defined that I'm not ready to
   * make right now (very close to 1.1 release). We'll be forced to
   * revisit this when/if a jackhmmer analog in infernal is
   * ever implemented - in that case we will want to handle EL
   * emissions (more) correctly.
   */
  ESL_ALLOC(used_el, sizeof(int) * (msa->alen+1));
  esl_vec_ISet(used_el, msa->alen+1, FALSE);

  for (idx = 0; idx < msa->nseq; idx++) {
    if((status = Transmogrify(cm, errbuf, mtr, msa->ax[idx], used_el, msa->alen, &(tr[idx]))) != eslOK) return status;
    ParsetreeCountExceptTruncatedMPs(cm, tr[idx], msa->ax[idx], msa->wgt[idx]);
    /*ParsetreeDump(cfg->ofp, tr[idx], cm, msa->ax[idx]);*/
  }

  /* make a copy of the emission count vectors, but in double format,
   * we want a stable copy of these counts to use to determine mean
   * posterior estimates using a dirichlet prior, and we don't want
   * those counts to change as we add counts from truncated MP
   * emissions in each parsetree, which would make CM
   * parameterization dependent on the order of sequences in the
   * input alignment and would make mean posterior estimates based on
   * partial MP emissions, which seems dubious. (We need it to be
   * doubles because doubles are required by
   * esl_mixdchlet_MPParamaters().)
   */
  ESL_ALLOC(dbl_e, cm->M * sizeof(double *));
  for(v = 0; v < cm->M; v++) { 
    dbl_e[v] = NULL;
    if(cm->sttype[v] == MP_st) { 
      ESL_ALLOC(dbl_e[v], cm->abc->K * cm->abc->K * sizeof(double)); 
      for(a = 0; a < (cm->abc->K * cm->abc->K); a++) { 
        dbl_e[v][a] = (double) cm->e[v][a];
      }
    }
  }
  for (idx = 0; idx < msa->nseq; idx++) {
    ParsetreeCountOnlyTruncatedMPs(cm, tr[idx], msa->ax[idx], msa->wgt[idx], dbl_e, cfg->pri);
  }

  free(used_el);
  cm->nseq     = msa->nseq;
  cm->eff_nseq = msa->nseq;

  if(cfg->be_verbose && do_print) { 
    fprintf(cfg->ofp, "done.  ");
    esl_stopwatch_Stop(w);
    esl_stopwatch_Display(cfg->ofp, w, "CPU time: ");
  }

  /* Set transition counts into ROOT_IL and ROOT_IR to 0, we don't
   * learn those counts from the alignment, unless --v1p0 (b/c we used
   * to in versions up to v1.0.2) or --iflank (which turns this
   * specific behavior off). The emission scores for these states will
   * be zeroed later so we don't touch them.
   */
  if((! esl_opt_GetBoolean(go, "--v1p0")) && (! esl_opt_GetBoolean(go, "--iflank"))) { 
    if((status = cm_zero_flanking_insert_counts(cm, errbuf)) != eslOK) return status;
  }

  /* ensure the dual insert states we will detach were populated with 0 counts */
  if(!(esl_opt_GetBoolean(go, "--nodetach")))
    {
      if(cfg->be_verbose && do_print) { 
        esl_stopwatch_Start(w);
        fprintf(cfg->ofp, "%-40s ... ", "Finding and checking dual inserts");
      }
      cm_find_and_detach_dual_inserts(cm, 
                                      TRUE,   /* Do check (END_E-1) insert states have 0 counts */
                                      FALSE); /* Don't detach the states yet, wait til CM is priorified */
      if (cfg->be_verbose && do_print) {
        fprintf(cfg->ofp, "done.  ");
        esl_stopwatch_Stop(w);
        esl_stopwatch_Display(cfg->ofp, w, "CPU time: ");
      }
    }

  /* create the emitmap */
  if(cm->emap == NULL) cm->emap = CreateEmitMap(cm);

  /* set the EL self transition probability */
  cm->el_selfsc = sreLOG2(esl_opt_GetReal(go, "--elself"));

  /* set the beta parameters, these will be used to calculate W and QDBs that get stored in the CM file */
  cm->beta_W         = esl_opt_GetReal(go, "--betaW");
  cm->qdbinfo->beta1 = esl_opt_GetReal(go, "--beta1");
  cm->qdbinfo->beta2 = esl_opt_GetReal(go, "--beta2");

  /* set the cm->null2_omega and cm->null3_omega parameters */
  if(esl_opt_IsUsed(go, "--n2omega")) { /* user set --n2omega, use that */
    cm->null2_omega = esl_opt_GetReal(go, "--n2omega");
  }
  else { /* user didn't set --n2omega, definition of cm->null2_omega depends on whether --p56 was set or not */
    cm->null2_omega = ((esl_opt_GetBoolean(go, "--p56") == TRUE) ? V1P0_NULL2_OMEGA : esl_opt_GetReal(go, "--n2omega"));
  }
  if(esl_opt_IsUsed(go, "--n3omega")) { /* user set --n3omega, use that */
    cm->null3_omega = esl_opt_GetReal(go, "--n3omega");
  }
  else { /* user didn't set --n3omega, definition of cm->null3_omega depends on whether --p56 was set or not */
    cm->null3_omega = ((esl_opt_GetBoolean(go, "--p56") == TRUE) ? V1P0_NULL3_OMEGA : esl_opt_GetReal(go, "--n3omega"));
  }

  /* Before converting to probabilities, save a count vector file, if asked.
   * Used primarily for making data files for training priors.
   */
  if (cfg->cfp != NULL) { 
    if ((status = print_countvectors(cfg->cfp, cm)) != eslOK) goto ERROR;
  }

  *ret_cm  = cm;
  if(ret_mtr == NULL) FreeParsetree(mtr);
  else *ret_mtr = mtr;
  if(ret_msa_tr == NULL) {
    for(idx = 0; idx < msa->nseq; idx++)
      FreeParsetree(tr[idx]);
    free(tr);
    tr = NULL;
  }
  else *ret_msa_tr = tr;

  if(w != NULL) esl_stopwatch_Destroy(w);
  if(dbl_e != NULL) { 
    for(v = 0; v < cm->M; v++) { 
      if(dbl_e[v] != NULL) {
        free(dbl_e[v]);
      }
    }
    free(dbl_e);
    dbl_e = NULL;
  }
  return eslOK;

 ERROR:
  if(mtr != NULL) FreeParsetree(mtr);
  if(tr != NULL) { 
    for(idx = 0; idx < msa->nseq; idx++)
      FreeParsetree(tr[idx]);
    free(tr);
    tr = NULL;
  }
  if(w != NULL) esl_stopwatch_Destroy(w);
  if(dbl_e != NULL) { 
    for(v = 0; v < cm->M; v++) { 
      if(dbl_e[v] != NULL) {
        free(dbl_e[v]);
      }
    }
    free(dbl_e);
    dbl_e = NULL;
  }
  return status;
}

 /* set_cm_pknots()
  * Feature B (pseudoknot passthrough). Project the captured, partition-faithful
  * full-WUSS pseudoknot string <pknot_ss> (alignment resolution, input pknot
  * letters preserved by esl_wuss_full) onto the CM's consensus columns via
  * cm->map, drop any pseudoknot pair with an end in a non-consensus (insert)
  * column, canonicalize the surviving pknot letters to A,B,C... in 5' order, and
  * store the result in cm->pknot, setting CMH_PKNOT. If <pknot_ss> is NULL or no
  * pseudoknot survives projection, cm->pknot is left NULL and the flag unset (so
  * pknot-free families stay byte-identical to old behavior). Requires cm->map,
  * which HandModelmaker always sets (CMH_MAP).
  *
  * The stored string is 1..clen with cm->pknot[0]=' ', [clen+1]='\0': a canonical
  * pknot letter at each pseudoknot consensus column, '.' everywhere else. Only the
  * pseudoknots are stored; nested structure is always re-derived from cm->cmcons.
  */
 static int
 set_cm_pknots(CM_t *cm, char *pknot_ss, char *errbuf)
 {
   int   status;
   int  *ct  = NULL;             /* base-pair partners of pknot_ss (incl pknots), 1..alen */
   int  *a2c = NULL;             /* a2c[apos] = consensus col for alignment col apos, or 0 (insert) */
   char *pk  = NULL;             /* consensus-resolution pknot string, 1..clen */
   char  relabel[26];            /* input pknot stem letter (idx) -> canonical letter */
   int   alen, apos, cpos, partner, nk = 0, nextlab = 0, i;

   if (pknot_ss == NULL || ! (cm->flags & CMH_MAP)) return eslOK;
   alen = strlen(pknot_ss);

   ESL_ALLOC(ct, sizeof(int) * (alen+1));
   if ((status = esl_wuss2ct(pknot_ss, alen, ct)) != eslOK) ESL_XFAIL(status, errbuf, "Failed to derive pseudoknot pairing from consensus structure");

   /* reverse map: which alignment columns are consensus (match) columns */
   ESL_ALLOC(a2c, sizeof(int) * (alen+1));
   esl_vec_ISet(a2c, alen+1, 0);
   for (cpos = 1; cpos <= cm->clen; cpos++) a2c[cm->map[cpos]] = cpos;

   /* project pknot letters onto consensus columns, dropping orphan pairs */
   ESL_ALLOC(pk, sizeof(char) * (cm->clen+2));
   pk[0] = ' ';
   for (cpos = 1; cpos <= cm->clen; cpos++) pk[cpos] = '.';
   pk[cm->clen+1] = '\0';

   for (cpos = 1; cpos <= cm->clen; cpos++) {
     apos = cm->map[cpos];
     if (isalpha((int) pknot_ss[apos-1])) {
       partner = ct[apos];
       if (partner >= 1 && a2c[partner] != 0) { pk[cpos] = pknot_ss[apos-1]; nk++; }
       /* else: pknot partner falls in an insert column -> orphan, leave '.' */
     }
   }

   if (nk > 0) {
     /* canonical relabel: distinct input pknot stems -> A,B,C... by 5' order */
     for (i = 0; i < 26; i++) relabel[i] = 0;
     for (cpos = 1; cpos <= cm->clen; cpos++) {
       char c = pk[cpos];
       if (isupper((int) c)) {
         i = c - 'A';
         if (relabel[i] == 0) {
           if (nextlab >= 26) ESL_XFAIL(eslEINVAL, errbuf, "More than 26 distinct pseudoknot stems survive in the consensus; cannot relabel to A-Z without emitting non-alphabetic (invalid) WUSS");
           relabel[i] = (char) ('A' + (nextlab++));
         }
         pk[cpos] = relabel[i];
       }
       else if (islower((int) c)) {
         i = c - 'a';
         if (relabel[i] == 0) {                                         /* defensive: close seen before open */
           if (nextlab >= 26) ESL_XFAIL(eslEINVAL, errbuf, "More than 26 distinct pseudoknot stems survive in the consensus; cannot relabel to A-Z without emitting non-alphabetic (invalid) WUSS");
           relabel[i] = (char) ('A' + (nextlab++));
         }
         pk[cpos] = (char) tolower((int) relabel[i]);
       }
     }
     if (cm->pknot != NULL) free(cm->pknot);
     cm->pknot = pk; pk = NULL;
     cm->flags |= CMH_PKNOT;
   }

   if (pk  != NULL) free(pk);
   free(a2c);
   free(ct);
   return eslOK;

  ERROR:
   if (pk  != NULL) free(pk);
   if (a2c != NULL) free(a2c);
   if (ct  != NULL) free(ct);
   return status;
 }

 /* annotate()
  * Transfer annotation information from MSA to new CM.
  *
  * We've ensured the msa has a name in set_msa_name() so if
  * for some inconceivable reason it doesn't
  * we die.
  *
  */
 static int
 annotate(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, ESL_MSA *msa, CM_t *cm, char *pknot_ss)
 {
   int status = eslOK;
   ESL_STOPWATCH *w = NULL;

  if (cfg->be_verbose) {
    w = esl_stopwatch_Create();
    esl_stopwatch_Start(w);
    fprintf(cfg->ofp, "%-40s ... ", "Transferring MSA annotation");
    fflush(cfg->ofp);
  }

  if ((status = cm_SetName           (cm, msa->name))                    != eslOK)  ESL_XFAIL(status, errbuf, "Unable to set name for CM");
  if ((status = cm_SetAccession      (cm, msa->acc))                     != eslOK)  ESL_XFAIL(status, errbuf, "Failed to record MSA accession");
  if ((status = cm_SetDescription    (cm, msa->desc))                    != eslOK)  ESL_XFAIL(status, errbuf, "Failed to record MSA description");
  if ((status = cm_AppendComlog      (cm, go->argc, go->argv, FALSE, 0)) != eslOK)  ESL_XFAIL(status, errbuf, "Failed to record command log");
  if ((status = cm_SetCtime          (cm))                               != eslOK)  ESL_XFAIL(status, errbuf, "Failed to record timestamp");

   /* Feature B: project captured pseudoknots onto consensus columns and store in cm->pknot */
   if ((status = set_cm_pknots        (cm, pknot_ss, errbuf))             != eslOK)  goto ERROR;

   if (cfg->be_verbose) {
     fprintf(cfg->ofp, "done.  ");
     esl_stopwatch_Stop(w);
     esl_stopwatch_Display(cfg->ofp, w, "CPU time: ");
   }

  if(w != NULL) esl_stopwatch_Destroy(w);
  return eslOK;

 ERROR:
  if (cfg->be_verbose) { 
    fprintf(cfg->ofp, "FAILED.  ");
    esl_stopwatch_Stop(w);
    esl_stopwatch_Display(cfg->ofp, w, "CPU time: ");
  }
  if(w != NULL) esl_stopwatch_Destroy(w);
  return status;
}

/* set_model_cutoffs()
 * If the msa had them available, set the Rfam
 * cutoffs in the model.
 * 
 * Always returns eslOK;
 * 
 */
static int
set_model_cutoffs(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, ESL_MSA *msa, CM_t *cm)
{
  if(msa->cutset[eslMSA_TC1]) { 
    cm->tc = msa->cutoff[eslMSA_TC1];
    cm->flags |= CMH_TC;
  }
  if(msa->cutset[eslMSA_GA1]) { 
    cm->ga = msa->cutoff[eslMSA_GA1];
    cm->flags |= CMH_GA;
  }
  if(msa->cutset[eslMSA_NC1]) { 
    cm->nc = msa->cutoff[eslMSA_NC1];
    cm->flags |= CMH_NC;
  }
  return eslOK;
}

/* set_effective_seqnumber()
 * Incept:    EPN, Fri Jul 27 10:38:11 2007
 * <cm> comes in with weighted observed counts. It goes out with
 * those observed counts rescaled to sum to the "effective sequence
 * number". 
 *
 * <prior> is needed because we may need to parameterize test models
 * looking for the right relative entropy. (for --eent, the default)
 *
 * Based on HMMER3's hmmbuild func of same name, we don't allow
 * --eclust here though.
 */
static int
set_effective_seqnumber(const ESL_GETOPTS *go, const struct cfg_s *cfg,
                        char *errbuf, ESL_MSA *msa, CM_t *cm, const Prior_t *pri)
{
  int status;
  double neff;
  double max_neff;
  int used_hmm_etarget = FALSE;
  ESL_STOPWATCH *w = NULL;

  g_ere.outcome     = ERE_NONE;
  g_ere.etarget     = 0.;
  g_ere.max_neff    = 0.;
  g_ere.esim_forced = FALSE;
  g_lowre.esim_forced = FALSE; /* set by build_and_calibrate_p7_filter() (brief 26_0824-099) */
  g_lowre.emod        = -1;    /* set by build_and_calibrate_p7_filter() (brief 26_0823-031) */
  g_eset.default_effn = 0.;
  g_eset.ratio        = -1.;
  g_ere.default_effn  = 0.;

  if(cfg->be_verbose) { 
    w = esl_stopwatch_Create();
    esl_stopwatch_Start(w);
    fprintf(cfg->ofp, "%-40s ... ", "Set effective sequence number");
    fflush(cfg->ofp);
  }

  if((esl_opt_GetBoolean(go, "--enone")) || ( esl_opt_IsOn(go, "--rsearch")))
    {
      neff = msa->nseq;
      if(cfg->be_verbose) fprintf(cfg->ofp, "done.  ");
    }
  else if(esl_opt_IsOn(go, "--eset")) 
    {
      neff = esl_opt_GetReal(go, "--eset");
      /* the --eset ratio to the default solve's eff seq # (brief 26_0823-041) */
      if ((status = default_effn(go, cm, pri, errbuf, &(g_eset.default_effn))) != eslOK) return status;
      g_eset.ratio = neff / g_eset.default_effn;
      if(cfg->be_verbose) fprintf(cfg->ofp, "done.  ");
      cm->eff_nseq = neff;
      cm_Rescale(cm, neff / (float) msa->nseq);
    }
  else if (esl_opt_GetBoolean(go, "--eent") == TRUE)
    {
      double etarget; 
      double hmm_etarget; 
      double hmm_re;
      int clen = 0;
      int nd;
      for(nd = 0; nd < cm->nodes; nd++) { 
        if(cm->ndtype[nd] == MATP_nd) clen += 2;
        else if(cm->ndtype[nd] == MATL_nd) clen += 1;
        else if(cm->ndtype[nd] == MATR_nd) clen += 1;
      }
      if(esl_opt_GetBoolean(go, "--v1p0")) { 
        /* determine etarget with default method used by Infernal version 1.0-->1.0.2 */
        if(cm->abc->type != eslRNA) cm_Fail("ERROR in default_target_relent(), alphabet not RNA!\n");
        etarget = cm_DefaultTargetRelEntropy(clen, 0, CM_ETARGET_RULE_V1P0); /* nbps unused by this rule */
      }
      else { 
        etarget = set_target_relent(go, cm->abc, clen);
      }

      max_neff = (esl_opt_IsUsed(go, "--emaxseq") ? esl_opt_GetReal(go, "--emaxseq") : (double) cm->nseq);
      status = cm_EntropyWeight(cm, pri, etarget, 
                                esl_opt_GetReal(go, "--eminseq"), 
                                max_neff,
                                FALSE, &hmm_re, &neff);
      /* Did we reach etarget? cm_EntropyWeight() returns exactly
       * <max_Neff> only when the rel entropy at <max_Neff> is still
       * below etarget; otherwise it returns <min_Neff> or a bisection
       * root strictly inside (0, max_Neff). So test the branch it took,
       * not the rel entropy against a tolerance. If the target was
       * reached, nothing below changes the solve. With --eforce, re-solve
       * a missed target with the cap raised to EFORCE_MAX_NEFF; don't
       * re-solve a reached one, because a different upper bracket moves
       * the bisection root slightly (brief 26_0824-088).
       * (brief 26_0824-089)
       */
      if(status == eslOK) { 
        g_ere.etarget  = etarget;
        g_ere.outcome  = (neff >= max_neff && max_neff > esl_opt_GetReal(go, "--eminseq")) ? ERE_SHORT : ERE_MET;
        if(g_ere.outcome == ERE_SHORT && esl_opt_GetBoolean(go, "--eforce")) { 
          max_neff = EFORCE_MAX_NEFF;
          status = cm_EntropyWeight(cm, pri, etarget, 
                                    esl_opt_GetReal(go, "--eminseq"), 
                                    max_neff,
                                    FALSE, &hmm_re, &neff);
          g_ere.outcome = (neff >= max_neff) ? ERE_UNREACHABLE : ERE_RAISED;
        }
        g_ere.max_neff = max_neff;
        /* a target missed at an --emaxseq cap: compare the cap with the
         * default solve's eff seq #, for output_result()'s gate (brief
         * 26_0823-041) */
        if(g_ere.outcome == ERE_SHORT && esl_opt_IsOn(go, "--emaxseq")) {
          if ((status = default_effn(go, cm, pri, errbuf, &(g_ere.default_effn))) != eslOK) return status;
        }
      }
      /* if --ehmmre <x> enabled, ensure HMM relative entropy per match column is at least <x>, if not,
       * recalculate neff so HMM relative entropy of <x> is achieved.
       */
      if( esl_opt_IsOn(go, "--ehmmre")) { 
        hmm_etarget = esl_opt_GetReal(go, "--ehmmre"); 
        printf("hmm_etarget: %f\n", hmm_etarget);
        if(hmm_re < hmm_etarget) { 
          status = cm_EntropyWeight(cm, pri, hmm_etarget, 
                                    esl_opt_GetReal(go, "--eminseq"), 
                                    max_neff, /* raised by --eforce only if the CM's target needed it */
                                    TRUE, &hmm_re, &neff); /* TRUE says: pretend model is an HMM for entropy weighting */
          if      (status == eslEMEM) ESL_FAIL(status, errbuf, "memory allocation failed");
          else if (status != eslOK)   ESL_FAIL(status, errbuf, "internal failure in entropy weighting algorithm");
          used_hmm_etarget = TRUE;
        }
      }
      if      (status == eslEMEM) ESL_FAIL(status, errbuf, "memory allocation failed");
      else if (status != eslOK)   ESL_FAIL(status, errbuf, "internal failure in entropy weighting algorithm");
      cm->eff_nseq = neff;
      cm_Rescale(cm, neff / (float) msa->nseq);

      if(cfg->be_verbose) { 
        if(used_hmm_etarget) fprintf(cfg->ofp, "done.  ");
        else                 fprintf(cfg->ofp, "done.  ");
        esl_stopwatch_Stop(w);
        esl_stopwatch_Display(cfg->ofp, w, "CPU time: ");
      }
    }
  if(w != NULL) esl_stopwatch_Destroy(w);

  return eslOK;
}

/* parameterize()
 * Converts counts to probability parameters.
 */
static int
parameterize(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, int do_print, CM_t *cm, const Prior_t *prior, float msa_nseq)
{
  int status; 
  ESL_STOPWATCH *w = NULL;

  if (cfg->be_verbose && do_print){
    w = esl_stopwatch_Create();
    esl_stopwatch_Start(w);
    fprintf(cfg->ofp, "%-40s ... ", "Converting counts to probabilities"); 
    fflush(cfg->ofp);
  }
  PriorifyCM(cm, prior); 

  if( esl_opt_IsOn(go, "--rsearch")) {
    rsearch_CMProbifyEmissions(cm, cfg->fullmat); /* use those probs to set CM probs from cts */
    /*debug_print_cm_params(cm);*/
  }

  if(! esl_opt_GetBoolean(go, "--nodetach")) /* Detach dual inserts where appropriate, if
                                              * we get here we've already checked these states */
    {
      cm_find_and_detach_dual_inserts(cm, 
                                      FALSE, /* Don't check states have 0 counts (they won't due to priors) */
                                      TRUE); /* Detach the states by setting trans probs into them as 0.0   */
    }

  if(! esl_opt_GetBoolean(go, "--iins")) { 
    /* set all insert emission probabilities equal to the cm->null probabilities */ 
    if((status = flatten_insert_emissions(cm)) != eslOK) ESL_FAIL(status, errbuf, "flatten_insert_emissions() failed");
    /* Note: flatten_insert_emissions() is purposefully a static
     * function local to cmbuild.c b/c once CM files are calibrated no
     * other executable (i.e. cmsearch) should be able to modify the
     * scores of the CM, as that would invalidate the E-value stats */
  }

  CMRenormalize(cm);
  /* don't CMLogoddsify() here, that will come when we configure with cm_Configure() */

  if (cfg->be_verbose && do_print) { 
    fprintf(cfg->ofp, "done.  ");
    esl_stopwatch_Stop(w);
    esl_stopwatch_Display(cfg->ofp, w, "CPU time: ");
  }
  if(w != NULL) esl_stopwatch_Destroy(w);

  return eslOK;
}

/* configure_model()
 * Configure the model. This determines QDBs and W.
 * If niter is 1, we possibly output in verbose mode,
 * else we don't.
 */
static int
configure_model(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, CM_t *cm, int iter)
{
  int status; 
  ESL_STOPWATCH *w = NULL;
  int nstarts, nexits, nd;

  if (iter == 1 && cfg->be_verbose){
    w = esl_stopwatch_Create();
    esl_stopwatch_Start(w);
    fprintf(cfg->ofp, "%-40s ... ", "Configuring model"); 
    fflush(cfg->ofp);
  }

  /* potentially redefine pbegin, pend based on command line options */
  /* (defaults are DEFAULT_PBEGIN, DEFAULT_PEND (set in CreateCMShell()) */
  if(esl_opt_IsUsed(go, "--pbegin")) cm->pbegin = esl_opt_GetReal(go, "--pbegin"); 
  if(esl_opt_IsUsed(go, "--pend"))   cm->pend   = esl_opt_GetReal(go, "--pend"); 

  /* possibly overwrite local begin probs such that all begin points are equiprobable (--pebegin) */
  if(esl_opt_GetBoolean(go, "--pebegin")) {
    nstarts = 0;
    for (nd = 2; nd < cm->nodes; nd++) 
      if (cm->ndtype[nd] == MATP_nd || cm->ndtype[nd] == MATL_nd || cm->ndtype[nd] == MATR_nd || cm->ndtype[nd] == BIF_nd) 
	nstarts++;
    cm->pbegin = 1.- (1./(1+nstarts));
  }
  /* possibly overwrite cm->pend so that local end prob from all legal states is fixed,
   * this is strange in that cm->pend may be placed as a number greater than 1., this number
   * is then divided by nexits in ConfigLocalEnds() to get the prob for each v --> EL transition,
   * this is guaranteed by the way we calculate it to be < 1.,  it's the argument from --pfend */
  if(esl_opt_IsOn(go, "--pfend")) {
    nexits = 0;
    for (nd = 1; nd < cm->nodes; nd++) {
      if ((cm->ndtype[nd] == MATP_nd || cm->ndtype[nd] == MATL_nd ||
	   cm->ndtype[nd] == MATR_nd || cm->ndtype[nd] == BEGL_nd ||
	   cm->ndtype[nd] == BEGR_nd) && 
	  cm->ndtype[nd+1] != END_nd)
	nexits++;
    }
    cm->pend = nexits * esl_opt_GetReal(go, "--pfend");
  }

  /* We must calculate QDBs for the main model (iter==1) so we can write
   * them to the CM file. The auxiliary model built in
   * build_and_calibrate_p7_filter() (iter==2) is never written to a
   * file and never has its bands or its W value read (all that is
   * taken from it is acm->mlp7's mat[]/ins[] and acm->eff_nseq), so
   * calculating its QDBs is pure waste -- and at genome scale it is
   * roughly a third of the entire cmbuild run. Skip it there; the
   * caller has already set acm->W. (briefs 26_0824-005/26_0824-019)
   */
  if(iter == 1) cm->config_opts |= CM_CONFIG_QDB;   
  else          cm->config_opts |= CM_CONFIG_NOQDB;

  /* if --refine, we have to set additional flags and configuration options
   * before calling cm_Configure().
   */
  if(esl_opt_IsUsed(go, "--refine")) { 
    cm->tau = esl_opt_GetReal(go, "--tau");  /* this will be DEFAULT_TAU unless changed at command line */

    /* update cm->align->opts */
    if     (esl_opt_GetBoolean(go, "--gibbs"))     { cm->align_opts |= CM_ALIGN_SAMPLE; }
    else if(esl_opt_GetBoolean(go, "--cyk"))       { cm->align_opts |= CM_ALIGN_CYK;    }
    else                                           { cm->align_opts |= CM_ALIGN_OPTACC; }
    if(! esl_opt_GetBoolean(go, "--notrunc")) { cm->align_opts |= CM_ALIGN_TRUNC; }

    if(esl_opt_GetBoolean(go, "--nonbanded"))   { 
      cm->align_opts |=  CM_ALIGN_SMALL; 
      cm->align_opts |=  CM_ALIGN_NONBANDED; 
      cm->align_opts |=  CM_ALIGN_CYK;
      cm->align_opts &= ~CM_ALIGN_OPTACC; /* turn optimal accuracy OFF */
    }
    else cm->align_opts  |= CM_ALIGN_HBANDED;
  
    if(esl_opt_GetBoolean(go, "--fins")) cm->align_opts  |= CM_ALIGN_FLUSHINSERTS;

    /* update cm->config_opts */
    if(! esl_opt_GetBoolean(go, "--notrunc")) { cm->config_opts |= CM_CONFIG_TRUNC; }
    if(esl_opt_GetBoolean(go, "--nonbanded")) cm->config_opts |= CM_CONFIG_NONBANDEDMX;

    if(esl_opt_GetBoolean(go, "-l")) { 
      cm->config_opts |= CM_CONFIG_LOCAL;
      cm->config_opts |= CM_CONFIG_HMMLOCAL;
      cm->config_opts |= CM_CONFIG_HMMEL;
    }
  }

  /* finally, configure the model */
  if((status = cm_Configure(cm, errbuf, -1)) != eslOK) return status;

  if (iter == 1 && cfg->be_verbose) { 
    fprintf(cfg->ofp, "done.  ");
    esl_stopwatch_Stop(w);
    esl_stopwatch_Display(cfg->ofp, w, "CPU time: ");
  }

  if(w != NULL) esl_stopwatch_Destroy(w);

  return eslOK;
}


/* set_consensus()
 * Set CM consensus using cm->cmcons. We have to do this
 * after configuring the model because bit scores must
 * be valid.
 */
static int
set_consensus(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, CM_t *cm)
{
  int status = eslOK;
  ESL_STOPWATCH *w = NULL;

  if (cfg->be_verbose) {
    w = esl_stopwatch_Create();
    esl_stopwatch_Start(w);
    fprintf(cfg->ofp, "%-40s ... ", "Setting CM consensus");
    fflush(cfg->ofp);
  }

  if(! (cm->flags & CMH_BITS)) ESL_XFAIL(eslEINVAL, errbuf, "Trying to set cm->consensus before bit scores are valid");

  if ((status = cm_SetConsensus  (cm, cm->cmcons, NULL)) != eslOK) ESL_XFAIL(status, errbuf, "Failed to calculate consensus sequence");

  if(esl_opt_IsUsed(go, "--consrf")) {
    /* overwrite cm->rf with cm->cmcons->cseq */
    if(cm->rf == NULL || (! (cm->flags & CMH_RF))) ESL_XFAIL(status, errbuf, "Failed to overwrite RF with consensus (--consrf)");
    strcpy(cm->rf, cm->consensus);
  }
  
  if (cfg->be_verbose) { 
    fprintf(cfg->ofp, "done.  ");
    esl_stopwatch_Stop(w);
    esl_stopwatch_Display(cfg->ofp, w, "CPU time: ");
  }

  if(w != NULL) esl_stopwatch_Destroy(w);
  return eslOK;

 ERROR:
  if (cfg->be_verbose) { 
    fprintf(cfg->ofp, "FAILED.  ");
    esl_stopwatch_Stop(w);
    esl_stopwatch_Display(cfg->ofp, w, "CPU time: ");
  }
  if(w != NULL) esl_stopwatch_Destroy(w);
  return status;
}

/* build_and_calibrate_p7_filter()
 * Derive the filter p7 HMM (the CM's ML p7 HMM) and, unless
 * <hp7_xform> is CM_HP7_ML, the HMM-only search HMM from the CM as
 * it will be written to the output file, calibrate both, and attach
 * them to <cm> (brief 26_0821-162, decision R0b). No separate filter
 * HMM is built: the CM file stores only their E-value parameters,
 * and every reader derives the same two HMMs from the CM. The caller
 * has set cm->hp7_alpha (determine_hp7_xform()). The work is done by
 * cm_p7_CalibrateDerivedFilterHMMs(), which cmconvert's conversion
 * shares (brief 26_0821-165).
 */
static int
build_and_calibrate_p7_filter(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, CM_t *cm, int hp7_xform)
{
  int status; 
  CM_P7_CALOPTS co;
  int do_sim;
  int ncpus = 0;
  ESL_STOPWATCH *w = NULL;

  if (cfg->be_verbose){
    w = esl_stopwatch_Create();
    esl_stopwatch_Start(w);
    fprintf(cfg->ofp, "%-40s ... ", "Calibrating p7 HMM filter"); 
    fflush(cfg->ofp);
  }

  /* --Esim: simulate glocal Fwd stats instead of predicting them, either
   * because the user asked, or because the build is outside the
   * predictor's trained domain (esim_forced_by(), ERE_UNREACHABLE
   * below, and a relative entropy below the default target outside the
   * lower-entropy predictor's domain, which
   * cm_p7_CalibrateDerivedFilterHMMs() decides from the CM as written
   * (briefs 26_0824-099/26_0824-102)). The glocal Fwd sample
   * size and tail fraction default to 5000 and 0.05 (brief 26_0824-086),
   * overriding both the option-table defaults and --Ebig's, unless
   * --EgfN/--Egftp were typed (brief 26_0824-087).
   */
  do_sim = (esl_opt_GetBoolean(go, "--Esim") || esim_forced_by(go, TRUE) != NULL) ? TRUE : FALSE;
  /* --eforce with an unreachable target leaves eff seq # at
   * EFORCE_MAX_NEFF, where the predictor can be far off (brief
   * 26_0824-088). That reaches the filter, which is the CM's ML HMM
   * (and so the HMM-only HMM too). Decided per model, unlike
   * esim_forced_by(). (brief 26_0824-089)
   */
  if(g_ere.outcome == ERE_UNREACHABLE) { 
    g_ere.esim_forced = TRUE;
    do_sim = TRUE;
  }

  /* Define relevant parameters: first, set all to default (the option
   * table's defaults, and the --Esim sample size and tail above) */
  cm_p7_CalOptsSetDefaults(&co, cm->clen, do_sim);

  /* now, modify if nec based on command-line options */
  if(esl_opt_IsUsed(go, "--ElL")) { 
    co.lmsvL = co.lvitL = co.lfwdL = esl_opt_GetInteger(go, "--ElL");
  }
  else if(esl_opt_IsUsed(go, "--Elcmult")) { 
    co.lmsvL = co.lvitL = co.lfwdL = esl_opt_GetReal(go, "--Elcmult") * cm->clen;
  }

  if(esl_opt_IsUsed(go, "--EgL")) { 
    co.gfwdL = esl_opt_GetInteger(go, "--EgL");
  }
  else if(esl_opt_IsUsed(go, "--Egcmult")) { 
    co.gfwdL = esl_opt_GetReal(go, "--Egcmult") * cm->clen;
  }

  if(esl_opt_GetBoolean(go, "--Ebig")) { /* was --Efitlam, which never fitted lambda */
    co.lmsvN   = 10000;
    co.lvitN   = 10000;
    co.lfwdN   = 10000;
    co.lftailp = 0.01;
    if(! do_sim) { /* cm_p7_Calibrate() applies the glocal Fwd tau correction at this N (brief 26_0824-106) */
      co.gfwdN   = 10000;
      co.gftailp = 0.01;
    }
  }
  if(esl_opt_IsUsed(go, "--EmN"))   co.lmsvN   = esl_opt_GetInteger(go, "--EmN");
  if(esl_opt_IsUsed(go, "--EvN"))   co.lvitN   = esl_opt_GetInteger(go, "--EvN");
  if(esl_opt_IsUsed(go, "--ElfN"))  co.lfwdN   = esl_opt_GetInteger(go, "--ElfN");
  if(esl_opt_IsUsed(go, "--EgfN"))  co.gfwdN   = co.sim_gfwdN   = esl_opt_GetInteger(go, "--EgfN");
  if(esl_opt_IsUsed(go, "--Elftp")) co.lftailp = esl_opt_GetReal(go, "--Elftp");
  if(esl_opt_IsUsed(go, "--Egftp")) co.gftailp = co.sim_gftailp = esl_opt_GetReal(go, "--Egftp");
  co.seed = esl_opt_GetInteger(go, "--Eseed");

#ifdef HMMER_THREADS
  ncpus = ESL_MIN(esl_opt_GetInteger(go, "--cpu"), esl_threads_GetCPUCount());
#endif
  cm->hp7_xform = hp7_xform;
  if ((status = cm_p7_CalibrateDerivedFilterHMMs(cm, &co, ncpus, &g_lowre.esim_forced, &g_lowre.relent, &g_lowre.target, &g_lowre.emod, errbuf)) != eslOK) return status;

  if (cfg->be_verbose) { 
    fprintf(cfg->ofp, "done.  ");
    esl_stopwatch_Stop(w);
    esl_stopwatch_Display(cfg->ofp, w, "CPU time: ");
  }
  if(w != NULL) esl_stopwatch_Destroy(w);

  return eslOK;
}

/* determine_hp7_xform()
 * Incept:    EPN, Fri Oct 30 2026 (w/Claude)
 *
 * Purpose:   Choose the transform of the CM's ML p7 HMM that gives
 *            the HMM-only search HMM (brief 26_0821-162): for any CM,
 *            with or without basepairs (brief 26_0821-182),
 *            CM_HP7_H3PRI, backing out the alphas of the transition prior the CM was
 *            built with (cfg->pri), which are returned in <alpha>
 *            and stored in the CM file (brief 26_0821-165); or
 *            CM_HP7_ML if that prior's MATL->MATL transition priors
 *            are mixtures (possible only with --prior), which can't
 *            be backed out. The default, --p56/--v1p0 and --rsearch
 *            (which uses the default transition prior) priors are all
 *            single Dirichlets there.
 */
static int
determine_hp7_xform(const struct cfg_s *cfg, double *alpha)
{
  return Prior_HMMOnlyAlpha(cfg->pri, alpha) ? CM_HP7_H3PRI : CM_HP7_ML;
}

/* output_ere_outcome()
 * Incept:    EPN, Mon Oct  5 2026 (w/Claude)
 *
 * Purpose:   Report, in the per-model output just before the model's
 *            tabular line, what --ere/--eforce did (g_ere, set by
 *            set_effective_seqnumber()) (brief 26_0824-089):
 *
 *            ERE_SHORT:       a WARNING with the target and the rel
 *                             entropy achieved at the cap, only if
 *                             --ere was given (a default --eent build
 *                             with few sequences misses its target
 *                             too often to be worth a line).
 *            ERE_RAISED:      a NOTE that eff seq # now exceeds nseq.
 *            ERE_UNREACHABLE: a WARNING with the target and the rel
 *                             entropy achieved at the ceiling, and
 *                             whether the filter stats were simulated.
 *
 *            Lines go to cfg->ofp only (stdout or -o); stderr carries
 *            errors only (brief 26_0821-135). Nothing is printed for
 *            any other outcome.
 *
 *            The achieved rel entropy is the model's CM mean match rel
 *            entropy, the value in the tabular line's CM column. The
 *            target is the effective one, max(--ere, length floor)
 *            (set_target_relent()); "(length floor)" marks a floor
 *            above --ere.
 *
 * Returns:   eslOK.
 */
static int
output_ere_outcome(const ESL_GETOPTS *go, const struct cfg_s *cfg, ESL_MSA *msa, CM_t *cm)
{
  char line[1024];
  char *floornote = (esl_opt_IsOn(go, "--ere") && g_ere.etarget > esl_opt_GetReal(go, "--ere")) ? " (length floor)" : "";

  if(g_ere.outcome == ERE_SHORT && esl_opt_IsUsed(go, "--ere")) { 
    if(esl_opt_IsUsed(go, "--emaxseq")) 
      snprintf(line, sizeof(line), "# WARNING: %s: --ere target %.3f bits%s not reached; achieved %.3f bits at --emaxseq %g.\n",
               cm->name, g_ere.etarget, floornote, cm_MeanMatchRelativeEntropy(cm), g_ere.max_neff);
    else 
      snprintf(line, sizeof(line), "# WARNING: %s: --ere target %.3f bits%s not reached; achieved %.3f bits at eff seq # = nseq (%d); see --eforce.\n",
               cm->name, g_ere.etarget, floornote, cm_MeanMatchRelativeEntropy(cm), msa->nseq);
  }
  else if(g_ere.outcome == ERE_RAISED) { 
    snprintf(line, sizeof(line), "# NOTE: %s: --eforce raised eff seq # above nseq (%d -> %.2f) to reach --ere target %.3f bits%s.\n",
             cm->name, msa->nseq, cm->eff_nseq, g_ere.etarget, floornote);
  }
  else if(g_ere.outcome == ERE_UNREACHABLE) { 
    snprintf(line, sizeof(line), "# WARNING: %s: --ere target %.3f bits%s unreachable; achieved %.3f bits at maximum eff seq #%s.\n",
             cm->name, g_ere.etarget, floornote, cm_MeanMatchRelativeEntropy(cm),
             g_ere.esim_forced ? "; glocal Fwd filter stats simulated (--Esim)" : "");
  }
  else return eslOK;

  fputs(line, cfg->ofp);
  fflush(cfg->ofp);
  return eslOK;
}

/* output_lowre_note()
 * Incept:    EPN, Tue Nov 24 2026 (w/Claude)
 *
 * Purpose:   If <cm>'s glocal Fwd filter stats were simulated because
 *            its relative entropy is below the default target and it
 *            is outside the lower-entropy predictor's domain (g_lowre,
 *            set by build_and_calibrate_p7_filter()), say so in the
 *            per-model output, just before the model's tabular line,
 *            after any output_ere_outcome() line (brief 26_0824-099).
 *            Like that function's lines, this goes to cfg->ofp only.
 *
 * Returns:   eslOK.
 */
static int
output_lowre_note(const struct cfg_s *cfg, CM_t *cm)
{
  if(! g_lowre.esim_forced) return eslOK;
  fprintf(cfg->ofp, "# NOTE: %s: relative entropy %.3f bits is below the default target %.3f bits; glocal Fwd filter stats simulated (--Esim).\n",
          cm->name, g_lowre.relent, g_lowre.target);
  fflush(cfg->ofp);
  return eslOK;
}

/* output_no_evalue_note()
 * Incept:    EPN, Wed Nov 25 2026 (w/Claude)
 *
 * Purpose:   If output_result() wrote no E-value statistics for an
 *            entropy-modified CM because cmbuild can't predict them
 *            (<reason>, a noev_reason_e), say so and what to do, in
 *            the per-model output after the --ere lines and before the
 *            tabular line (brief 26_0823-031).
 */
static int
output_no_evalue_note(const ESL_GETOPTS *go, const struct cfg_s *cfg, CM_t *cm, int reason)
{
  static char *eopts[] = { "--ere", "--eforce", "--enone", "--eset", "--emaxseq", "--eminseq", "--esigma", "--ehmmre" };
  char used[128] = "";
  int  i;

  if(reason == NOEV_ERE_UNREACHABLE) {
    fprintf(cfg->ofp, "# WARNING: %s: NO E-value statistics were written: cmbuild can't predict them\n", cm->name);
    fprintf(cfg->ofp, "# reliably for a model whose --ere target is unreachable with --eforce.\n");
    fprintf(cfg->ofp, "# Run 'cmcalibrate' on this CM before using cmsearch/cmscan\n");
    fprintf(cfg->ofp, "# (use 'cmcalibrate --nonull3' if you will search with --nonull3).\n");
  }
  else if(reason == NOEV_EMAXSEQ_MAX) {
    fprintf(cfg->ofp, "# WARNING: %s: NO E-value statistics were written: cmbuild can't predict them\n", cm->name);
    fprintf(cfg->ofp, "# reliably for a model whose --ere target is not reached even at --emaxseq %g,\n", esl_opt_GetReal(go, "--emaxseq"));
    fprintf(cfg->ofp, "# %.*fx its default effective sequence number (%.2f); they were tested only up to %.1fx.\n",
            (cm->eff_nseq / g_ere.default_effn < 100. ? 1 : 0), cm->eff_nseq / g_ere.default_effn, g_ere.default_effn, ESET_RATIO_MAX);
    fprintf(cfg->ofp, "# Run 'cmcalibrate' on this CM before using cmsearch/cmscan\n");
    fprintf(cfg->ofp, "# (use 'cmcalibrate --nonull3' if you will search with --nonull3).\n");
  }
  else if(reason == NOEV_ESET_RANGE) {
    fprintf(cfg->ofp, "# WARNING: %s: NO E-value statistics were written: cmbuild can't predict them\n", cm->name);
    fprintf(cfg->ofp, "# reliably for --eset %g, %.*fx the model's default effective sequence number (%.2f);\n",
            esl_opt_GetReal(go, "--eset"), (g_eset.ratio < 10. ? 2 : g_eset.ratio < 100. ? 1 : 0), g_eset.ratio, g_eset.default_effn);
    fprintf(cfg->ofp, "# they were tested only from %.2fx to %.1fx.\n", ESET_RATIO_MIN, ESET_RATIO_MAX);
    fprintf(cfg->ofp, "# Run 'cmcalibrate' on this CM before using cmsearch/cmscan\n");
    fprintf(cfg->ofp, "# (use 'cmcalibrate --nonull3' if you will search with --nonull3).\n");
  }
  else if(reason == NOEV_NO_ERE_CELLS) {
    /* name the weighting options that were used */
    for(i = 0; i < (int) (sizeof(eopts) / sizeof(eopts[0])); i++)
      if(esl_opt_IsUsed(go, eopts[i])) {
        if(used[0] != '\0') strcat(used, " ");
        strcat(used, eopts[i]);
      }
    fprintf(cfg->ofp, "# WARNING: %s: NO E-value statistics were written: cmbuild can't predict them\n", cm->name);
    fprintf(cfg->ofp, "# reliably for a model with no base pairs and consensus length %d built with\n", cm->clen);
    if(used[0] != '\0') fprintf(cfg->ofp, "# non-default entropy weighting (%s). cmsearch and cmscan search\n", used);
    else                 fprintf(cfg->ofp, "# non-default entropy weighting. cmsearch and cmscan search\n");
    fprintf(cfg->ofp, "# a model with no base pairs in HMM-only mode by default, which doesn't need them;\n");
    fprintf(cfg->ofp, "# to search in CM mode (--nohmmonly), run 'cmcalibrate' on this CM first.\n");
  }
  else return eslOK;

  fflush(cfg->ofp);
  return eslOK;
}

/* Measured accuracy of fastcal's E-values for --eset builds, by band of
 * the ratio of --eset to the model's default eff seq #: the signed 95%
 * interval (2.5th and 97.5th percentiles over builds) of log10(predicted
 * E-value / true E-value) at the score that truly occurs at 10 random
 * hits per Mb, in local Inside (cmsearch's default) and glocal Inside
 * (-g); < 0 = predicted E-values too low. 44 held-out Rfam families per
 * band (brief 26_0823-033 section 6a). Raised bands are the ere
 * predictor's; the lowered bands (< 1x) were re-scored with the default
 * predictor lowered builds now get (brief 26_0823-041,
 * brief041_run/out/r3final.txt).
 */
static const struct {
  double rlo, rhi;           /* band: rlo <= ratio < rhi */
  const char *label;
  double li_lo, li_hi;       /* local Inside,  log10 */
  double gi_lo, gi_hi;       /* glocal Inside, log10 */
} eset_band[] = {
  { ESET_RATIO_MIN, 0.5,            "0.1-0.5x", -1.1180, +0.4134, -0.1832, +2.2556 },
  { 0.5,            1.0,            "0.5-1x",   -0.6747, +0.3304, -0.2006, +0.6513 },
  { 1.0,            2.0,            "1-2x",     -0.9268, +0.6447, -0.9966, +1.6414 },
  { 2.0,            5.0,            "2-5x",     -0.8572, +0.7956, -1.6250, +1.7940 },
  { 5.0,            10.0,           "5-10x",    -0.8749, +0.6948, -2.3016, +2.4296 },
  { 10.0,           ESET_RATIO_MAX, "10-60x",   -1.2509, +0.7625, -3.1546, +2.8074 },
};

/* fold_phrase(): "N-fold too low" / "N-fold too high" for a signed
 * log10 E-value error <x>: N with one decimal below 2-fold, else a whole
 * number, with 2 significant digits from 100 up. The interval ends rest
 * on 1-2 of 44 builds, so more digits would only suggest precision they
 * don't have [EPN 2026-12-14]. */
static void
fold_phrase(double x, char *buf, int n)
{
  double f = pow(10., fabs(x));
  if      (f < 2.)   snprintf(buf, n, "%.1f-fold too %s", f, x < 0. ? "low" : "high");
  else if (f < 100.) snprintf(buf, n, "%.0f-fold too %s", f, x < 0. ? "low" : "high");
  else {
    double p = pow(10., floor(log10(f)) - 1.);
    snprintf(buf, n, "%.0f-fold too %s", floor(f / p + 0.5) * p, x < 0. ? "low" : "high");
  }
}

/* output_eset_note()
 * Incept:    EPN, Fri Dec 11 2026 (w/Claude)
 *
 * Purpose:   For an entropy-modified --eset build that got E-value
 *            parameters, say in the per-model output, after the other
 *            notes and before the tabular line, how far --eset is from
 *            the model's default eff seq # and how accurate fastcal's
 *            E-values were in that band (eset_band[]): the R3 warning
 *            (briefs 26_0823-031/26_0823-033/26_0823-041).
 *
 * Returns:   eslOK.
 */
static int
output_eset_note(const ESL_GETOPTS *go, const struct cfg_s *cfg, CM_t *cm, int no_glocal)
{
  char li_lo[64], li_hi[64], gi_lo[64], gi_hi[64];
  int  b;

  if (g_eset.ratio < 0.) return eslOK;
  for (b = 0; b < (int) (sizeof(eset_band) / sizeof(eset_band[0])); b++)
    if (g_eset.ratio >= eset_band[b].rlo && g_eset.ratio < eset_band[b].rhi) break;
  if (b == (int) (sizeof(eset_band) / sizeof(eset_band[0]))) {
    if (g_eset.ratio == ESET_RATIO_MAX) b--;  /* the range is closed at its top */
    else return eslOK;                        /* gated: no E-values written */
  }
  fold_phrase(eset_band[b].li_lo, li_lo, sizeof(li_lo));
  fold_phrase(eset_band[b].li_hi, li_hi, sizeof(li_hi));
  fold_phrase(eset_band[b].gi_lo, gi_lo, sizeof(gi_lo));
  fold_phrase(eset_band[b].gi_hi, gi_hi, sizeof(gi_hi));
  fprintf(cfg->ofp, "# WARNING: %s: --eset %g is %.2gx its default effective sequence number (%.2f);\n",
          cm->name, esl_opt_GetReal(go, "--eset"), g_eset.ratio, g_eset.default_effn);
  if (no_glocal != NOGL_NONE) /* no glocal parameters written: output_withheld_note() says why */
    fprintf(cfg->ofp, "#   at %s, predicted E-values were %s to %s (95%% interval).\n", eset_band[b].label, li_lo, li_hi);
  else {
    fprintf(cfg->ofp, "#   at %s, predicted E-values were %s to %s (95%% interval;\n", eset_band[b].label, li_lo, li_hi);
    fprintf(cfg->ofp, "#   glocal mode -g: %s to %s).\n", gi_lo, gi_hi);
  }
  fflush(cfg->ofp);
  return eslOK;
}

/* output_withheld_note()
 * Incept:    EPN, Mon Dec 14 2026 (w/Claude)
 *
 * Purpose:   If output_result() withheld a CM's glocal E-value
 *            parameters (<reason>, a nogl_reason_e), say which modes,
 *            why, and how to add them, in the per-model output after
 *            the other notes and before the tabular line (brief
 *            26_0823-043).
 */
static int
output_withheld_note(const ESL_GETOPTS *go, const struct cfg_s *cfg, CM_t *cm, int reason)
{
  if(reason == NOGL_ESET) {
    fprintf(cfg->ofp, "# WARNING: %s: no E-value parameters for glocal CYK and glocal Inside were written: --eset %g\n", cm->name, esl_opt_GetReal(go, "--eset"));
    fprintf(cfg->ofp, "# is %.1fx this model's default eff seq # (%.2f), where cmbuild can't predict them reliably.\n", g_eset.ratio, g_eset.default_effn);
    fprintf(cfg->ofp, "# Glocal searches (cmsearch/cmscan -g) need them: to add them, run\n");
    fprintf(cfg->ofp, "# 'cmcalibrate --replace-fastcal' on this CM (it recalibrates the local modes too).\n");
  }
  else if(reason == NOGL_NOSS_LONG) {
    fprintf(cfg->ofp, "# WARNING: %s: no E-value parameters for glocal CYK and glocal Inside were written: cmbuild\n", cm->name);
    fprintf(cfg->ofp, "# can't predict them reliably for a model with no base pairs and consensus length %d.\n", cm->clen);
    fprintf(cfg->ofp, "# Searches of such a model are HMM-only by default and don't need them; glocal CM searches\n");
    fprintf(cfg->ofp, "# (-g --nohmmonly) do: to add them, run 'cmcalibrate --replace-fastcal' on this CM\n");
    fprintf(cfg->ofp, "# (it recalibrates the local modes too).\n");
  }
  else return eslOK;

  fflush(cfg->ofp);
  return eslOK;
}

/* esim_forced_by()
 * Incept:    EPN, Fri Oct  2 2026 (w/Claude)
 *
 * Purpose:   Decide whether this build must simulate its glocal Forward
 *            filter stats (as with --Esim) because the trained predictor
 *            is unreliable for it (brief 26_0824-087):
 *
 *            --prior <f>: any custom prior (brief 26_0824-080 measured
 *               the predictor up to 25,382x off with one).
 *            --eset 0, when the filter HMM is the CM's ML HMM
 *               (brief 26_0824-078), as it is for every CM, with or
 *               without basepairs, since brief 26_0821-162. (With the
 *               separately built filter HMM of older versions, --eset
 *               never reached the filter.)
 *
 *            There is deliberately no option to turn this off.
 *
 * Args:      go             - command-line options
 *            filter_is_mlp7 - TRUE if the filter HMM is the CM's ML HMM
 *
 * Returns:   the forcing option as a string ("--prior" or "--eset 0"),
 *            or NULL if nothing forces simulation.
 */
static char *
esim_forced_by(const ESL_GETOPTS *go, int filter_is_mlp7)
{
  if (esl_opt_IsUsed(go, "--prior")) return "--prior";
  if (filter_is_mlp7 && esl_opt_IsOn(go, "--eset") && esl_opt_GetReal(go, "--eset") == 0.) return "--eset 0";
  return NULL;
}

/* set_target_relent()
 * Incept:    EPN, Tue Aug 17 09:14:15 2010
 *
 * Purpose:   Implements a length-dependent calculation of the target relative entropy
 *            per position, attempting to ensure that the information content of
 *            the model is high enough to find local alignments; but don't set it
 *            below a hard limit for RNA (DEFAULT_ETARGET).
 *            The calculation is cm_TargetRelEntropy(), shared with
 *            cm_DefaultTargetRelEntropy(), which cm_IsEntropyModified()
 *            uses to recognize a default-weighted CM (brief 26_0824-096);
 *            with no --ere and --esigma, this returns
 *            cm_DefaultTargetRelEntropy(clen, nbps, CM_ETARGET_RULE_CUR).
 *            
 * Args:      clen - consensus length (2*MATP + MATL + MATR)
 *
 */
static double
set_target_relent(const ESL_GETOPTS *go, const ESL_ALPHABET *abc, int clen)
{
  double re_target;
  double esigma = esl_opt_GetReal(go, "--esigma"); /* default Infernal/HMMER3 sigma is 45.0 (DEFAULT_ESIGMA) */

  if(esl_opt_IsOn(go, "--ere")) { 
    re_target = esl_opt_GetReal(go, "--ere");
  }
  else {
    if(abc->type != eslRNA) cm_Fail("ERROR, alphabet not RNA, user needs to specify target entropy with --ere");
    /* the same target with or without basepairs; Infernal 1.1 used
     * 0.38 bits for models with 0 basepairs
     * (brief 26_0821-182) */
    re_target = DEFAULT_ETARGET;
  }
  /* the defn of etarget is identical to how hmmer3 does it in hmmer/src/p7_builder.c as of svn rev 3986 (04.16.12) */
  return cm_TargetRelEntropy(clen, re_target, esigma);
}

/* default_effn()
 * Incept:    EPN, Mon Dec 14 2026 (w/Claude)
 *
 * Purpose:   The eff seq # default entropy weighting would give <cm>
 *            (a count-based CM, not modified): the default target
 *            (cm_TargetRelEntropy() with DEFAULT_ETARGET and
 *            DEFAULT_ESIGMA, or the v1.0 rule with --v1p0), between
 *            DEFAULT_EMINSEQ and nseq, whatever weighting options were
 *            given. For the --eset ratio and the --emaxseq gate (brief
 *            26_0823-041).
 *
 * Returns:   eslOK, with the eff seq # in <*ret_effn>; an error code
 *            with <errbuf> filled if the solve fails.
 */
static int
default_effn(const ESL_GETOPTS *go, CM_t *cm, const Prior_t *pri, char *errbuf, double *ret_effn)
{
  double hmm_re, dtarget;
  int    dclen = 0;
  int    nd;
  int    status;

  for(nd = 0; nd < cm->nodes; nd++) { 
    if     (cm->ndtype[nd] == MATP_nd) dclen += 2;
    else if(cm->ndtype[nd] == MATL_nd) dclen += 1;
    else if(cm->ndtype[nd] == MATR_nd) dclen += 1;
  }
  dtarget = esl_opt_GetBoolean(go, "--v1p0") ? cm_DefaultTargetRelEntropy(dclen, 0, CM_ETARGET_RULE_V1P0) : cm_TargetRelEntropy(dclen, DEFAULT_ETARGET, DEFAULT_ESIGMA);
  status  = cm_EntropyWeight(cm, pri, dtarget, DEFAULT_EMINSEQ, (double) cm->nseq, FALSE, &hmm_re, ret_effn);
  if      (status == eslEMEM) ESL_FAIL(status, errbuf, "memory allocation failed");
  else if (status != eslOK)   ESL_FAIL(status, errbuf, "internal failure in entropy weighting algorithm");
  return eslOK;
}

/* set_msa_name() 
 * Make sure the alignment has a name; this name will
 * then be transferred to the model.
 * 
 * We can only do this for a single alignment in a file. For multi-MSA
 * files, each MSA is required to have a name already.
 *
 * Priority is:
 *      1. Use -n <name> if set, overriding any name the alignment might already have. 
 *      2. Use alignment's existing name, if non-NULL.
 *      3. Make a name, from alignment file name without path and without filename extension 
 *         (e.g. "/usr/foo/globins.slx" gets named "globins")
 * If none of these succeeds, return <eslEINVAL>.
 *         
 * If a multiple MSA database (e.g. Stockholm/Pfam), and we encounter
 * an MSA that doesn't already have a name, return <eslEINVAL> if nali > 1.
 * (We don't know we're in a multiple MSA database until we're on the second
 * alignment.)
 * 
 * If we're in MPI mode, we assume we're in a multiple MSA database,
 * even on the first alignment.
 * 
 * Because we can't tell whether we've got more than one
 * alignment 'til we're on the second one, these fatal errors
 * only happen after the first HMM has already been built.
 * Oh well.
 */
static int
set_msa_name(const ESL_GETOPTS *go, struct cfg_s *cfg, char *errbuf, ESL_MSA *msa)
{
  char *name = NULL;
  int   status;

  if (cfg->nali == 1)  /* first (only?) MSA in file: */
    {
      if(esl_opt_IsUsed(go, "-n")) 
	{  
	  if((status = esl_msa_SetName(msa, esl_opt_GetString(go, "-n"), -1)) != eslOK) return status;
	}
      else if (msa->name != NULL) 
	{ 
	  cfg->nnamed++;
	}
      else if (cfg->afp->bf->filename) 
	{ 
	  if ((status = esl_FileTail(cfg->afp->bf->filename, TRUE, &name)) != eslOK) return status; /* TRUE=nosuffix */	  
	  if ((status = esl_msa_SetName(msa, name, -1))                    != eslOK) return status;
	  free(name);
	}
      else ESL_FAIL(eslEINVAL, errbuf, "Failed to set model name: msa has no name, no msa filename, and no -n");
    }
  else 
    {
      if (esl_opt_IsUsed(go, "-n")) ESL_FAIL(eslEINVAL, errbuf, "Oops. Wait. You can't use -n with an alignment database.");
      else if (msa->name != NULL)   cfg->nnamed++;
      else                          ESL_FAIL(eslEINVAL, errbuf, "Oops. Wait. I need name annotation on each alignment in a multi MSA file; failed on #%d", cfg->nali);

      /* special kind of failure: the *first* alignment didn't have a name, and we used the filename to
       * construct one; now that we see a second alignment, we realize this was a boo-boo*/
      if (cfg->nnamed != cfg->nali) ESL_FAIL(eslEINVAL, errbuf, "Oops. Wait. I need name annotation on each alignment in a multi MSA file; first MSA didn't have one");
    }
  return eslOK;
}

/* Function: print_countvectors()
 * Date:     SRE, Tue May  7 16:21:10 2002 [St. Louis]
 *
 * Purpose:  Save emission count vectors to a file.
 *           Used to gather data for training Dirichlet priors.
 *
 * Args:     ofp    - open file to output count vectors to.
 *           cm     - a model containing counts (before probify'ing)
 *
 */
static int
print_countvectors(FILE *ofp, CM_t *cm)
{
  int   v,x;

  /* Print emission counts */
  for (v = 0; v < cm->M; v++) {
    if (cm->sttype[v] == MP_st || cm->sttype[v] == ML_st || cm->sttype[v] == MR_st) { 
      fprintf(ofp, "E\t%-7s ", UniqueStatetype(cm->stid[v]));
      if (cm->sttype[v] == MP_st) {
	for (x = 0; x < cm->abc->K*cm->abc->K; x++)
	  fprintf(ofp, "%8.3f ", cm->e[v][x]);
      } else {
	for (x = 0; x < cm->abc->K; x++)
	  fprintf(ofp, "%8.3f ", cm->e[v][x]);
      }
      fprintf(ofp, "\n");
    }
  }

  /* Print transition counts */
  for (v = 0; v < cm->M; v++) {
    if(cm->sttype[v] != B_st && cm->sttype[v] != E_st) {
      fprintf(ofp, "T\t%-7s : %-2d", UniqueStatetype(cm->stid[v]), cm->ndtype[(cm->ndidx[v] + 1)]);
      for (x = 0; x < cm->cnum[v]; x++) {
	fprintf(ofp, "%8.3f ", cm->t[v][x]);
      }
      fprintf(ofp, "\n");
    }
  }
  fprintf(ofp, "//\n");
  return eslOK;
}

/* EPN 08.18.05
 * model_trace_info_dump()
 * Function: model_trace_info_dump
 *
 * Purpose:  Given a trace from a sequence used to create the model, 
 *           print the subsequence length rooted at each start state.  
 *           The sequence positions in a Parsetree_t tr
 *           returned from Transmogrify refer to aligned positions.
 *           We want subsequence lengths that refer to unaligned lengths.
 * 
 * Args:    ofp      - filehandle to print to
 *          cm       - the CM
 *          tr       - the parsetree (trace)
 *          aseq     - the aligned sequence the trace corresponds to
 * Returns: (void) 
 */

void
model_trace_info_dump(FILE *ofp, CM_t *cm, Parsetree_t *tr, char *aseq)
{
  int status;
  int a, i, j, tpos, d, l, r;
  int *map;

  ESL_ALLOC(map, sizeof(int) * strlen(aseq));
  
  a=0;
  for (i = 0; i < strlen(aseq); i++)
    if (! esl_abc_CIsGap(cm->abc, aseq[i])) map[i] = a++;
    else map[i] = -1;

  for (tpos = 0; tpos < tr->n; tpos++)
    if(cm->sttype[tr->state[tpos]] == S_st)
      {
	l = tr->emitl[tpos]-1;
	r = tr->emitr[tpos]-1;
	i = map[l];
	j = map[r];
	/* tr->emitl[tpos]-1 might map to a gap (root node emits the gaps
	 * also). So we look for first residue that exists in the unaligned
	 * seq.  Then we do the same for j, looking backwards.
	 */ 
	while (i == -1)
	  i = map[++l];
	while (j == -1)
	  j = map[--r];

	d = j-i+1;
	/* assume ofp is open (probably not good) */
	fprintf(ofp, "state:%d d:%d\n", tr->state[tpos], d);
	/*fprintf(ofp, "state:%d d:%d i:%d j:%d emitl:%d emitr:%d\n", tr->state[tpos], d, i, j, tr->emitl[tpos], tr->emitr[tpos]);*/
      }
  free(map);

 ERROR:
  cm_Fail("Memory allocation error.");
}

/* convert_parsetrees_to_unaln_coords()
 *
 * Given a digitized MSA <msa> and parsetrees <tr> that correspond to 
 *  the ALIGNED coordinates in <msa>, modify tr[i]->emitl and tr[i]->emitr 
 * so they correspond with UNALIGNED coordinates. Written so we can call 
 * Parsetrees2Alignment() to make a  new msa, that will replace <msa> for 
 * training a CM.
 */
static int 
convert_parsetrees_to_unaln_coords(Parsetree_t **tr, ESL_MSA *msa)
{
  int status;
  int **map = NULL;
  int     i = 0;
  int     x = 0;
  int apos  = 1;
  int uapos = 1;
  /* contract check */
  if(! (msa->flags & eslMSA_DIGITAL)) cm_Fail("get_unaln_seqs_from_msa() msa is not digitized.\n");

  /* For each seq in the MSA, map the aligned sequences coords to 
   * the unaligned coords, we stay in digitized seq coords (1..alen)
   */
  ESL_ALLOC(map,   sizeof(int *)  * msa->nseq);
  for (i = 0; i < msa->nseq; i++) {
    ESL_ALLOC(map[i],   sizeof(int)  * (msa->alen+1));
    map[i][0] = -1; /* invalid */
    uapos = 1;
    for(apos = 1; apos <= msa->alen; apos++) { 
      if(esl_abc_XIsGap(msa->abc, msa->ax[i][apos]) ||
         esl_abc_XIsMissing(msa->abc, msa->ax[i][apos])) {
        map[i][apos] = -1;
      }
      else { /* not a gap, not missing */
        map[i][apos] = uapos++;
      }
    }
  }
  for (i = 0; i < msa->nseq; i++) {
    /* tr[i] is in alignment coords, convert it to unaligned coords, */
    for(x = 0; x < tr[i]->n; x++) {
      if(tr[i]->emitl[x] != -1)  tr[i]->emitl[x] = map[i][tr[i]->emitl[x]];
      if(tr[i]->emitr[x] != -1)  tr[i]->emitr[x] = map[i][tr[i]->emitr[x]];
    }
  }
  for (i = 0; i < msa->nseq; i++) free(map[i]);
  free(map);

  return eslOK;

 ERROR:
  cm_Fail("memory allocation error.");
  return status; /* NEVERREACHED */
}

/* Function: MSADivide()
 * EPN, Wed Mar 21 17:26:39 2007
 * 
 * Purpose:  Given an MSA, divide it into multiple MSAs, each with
 *           a different cluster of the original sequences. Each
 *           MSA will be used to construct a separate CM.
 *
 *           Different modes:
 *           
 *        1. if(do_all): each seq is its own cluster, so
 *           the number of new MSAs is number of seqs in input 
 *           master MSA. 
 *
 *        2. if(do_mindiff): define clusters
 *           such that we maximize the number of clusters while
 *           satisfying: minimum fractional difference b/t any 
 *           2 seqs in different clusters >= 'mindiff'. 
 *           The contract states that mindiff > 0. in this case.
 *           
 *        3. if(do_nc).: define clusters 
 *           such that we have exactly 'target_nc' clusters by
 *           searching for the 'mindiff' that gives exactly
 *           'target_nc' clusters. (We guarantee we can do this
 *           by rounding 'diff' fractional difference values b/t
 *           seqs to nearest 0.001). 
 *
 *        *. (NOT YET IMPLEMENTED)
 *           if(do_pickone): in mode 2 or 3, we select a single
 *           sequence from each cluster to represent that cluster. 
 *           The sequence is chosen that has the minimum average
 *           fractional difference with all other seqs in the cluster.
 *           (NOT YET IMPLEMENTED)
 *
 * Args:    
 * ESL_MSA *mmsa         - the master MSA, we cluster the seqs in this guy
 *                        and build a new MSA from each cluster
 * int     do_all       - TRUE (mode 1): each seq is its own cluster
 * int     do_mindiff   - TRUE (mode 2): satisfy clusters are at least mindiff different
 * int     do_nc        - TRUE (mode 3): set mindiff such that we get excatly target_nc clusters
 * float   mindiff      - the minimum fractional difference allowed
 *                        between 2 seqs of different clusters
 *                        (0. indicates mode 3) 
 * int     target_nc    - number of clusters to define (0 indicates mode 2)
 * int     do_orig      - TRUE to include the master MSA as one of the new MSAs
 * int    *ret_num_msa  - number of MSAs in ret_MSA
 * ESL_MSA  ***ret_cmsa - new MSAs, one for each cluster
 * char     *errbuf     - buffer for error messages
 *           
 * Return: ret_cmsa (alloc'ed here) and ret_num_msa
 */
int 
MSADivide(ESL_MSA *mmsa, int do_all, int do_mindiff, int do_nc, float mindiff, int target_nc,
	  int do_orig, int *ret_num_msa, ESL_MSA ***ret_cmsa, char *errbuf)
{
  int   status;        /* Easel status code */
  ESL_MSA **cmsa = NULL;/* the new MSAs we're creating from clusters of seqs in mmsa */
  int   i;             /* counter over sequences */
  int   m;             /* counter over new MSAs */
  int   n;             /* counter over tree nodes */
  ESL_TREE    *T = NULL;/* the tree, created by Single-Linkage Clustering */
  ESL_DMATRIX *D = NULL;/* the distance matrix */
  double *diff = NULL; /* [0..T->N-2], diff[n]= min distance between any leaf in right and
		        * left subtree of node n of tree T */
  int     nc;          /* number of clusters/MSAs  */
  int    *clust = NULL;/* [0..T->N-1], cluster number (0..nc-1) this seq is in */
  int    *csize = NULL;/* [0..nc-1], size of each cluster */
  int   **useme = NULL;/* [0.m.nc-1][0.i.N] TRUE to use seq i in new MSA m, FALSE not to */
  int     best;        /* 'best' node, returned by select_node() */
  void   *tmp;
  char   *buffer = NULL;
  int     ndigits;

  /* Contract check */
  if((do_all + do_nc + do_mindiff) != 1) ESL_FAIL(eslEINCOMPAT, errbuf, "MSADivide() exactly 1 of do_all, do_nc, do_mindiff must be TRUE.");
  if( do_nc && target_nc == 0)           ESL_FAIL(eslEINCOMPAT, errbuf, "MSADivide() target_nc is 0 but do_nc is TRUE!");
  if( do_mindiff && mindiff <= 0.)       ESL_FAIL(eslEINCOMPAT, errbuf, "MSADivide() mindiff is <= 0. but do_mindiff is TRUE!");
  if( do_mindiff && target_nc != 0)      ESL_FAIL(eslEINCOMPAT, errbuf, "MSADivide() do_mindiff is TRUE, but target_nc != 0");
  /* mmsa must be digital */
  if(!(mmsa->flags & eslMSA_DIGITAL))                 ESL_FAIL(eslEINCOMPAT, errbuf, "MSADivide() MSA is not digital.");

  if(do_nc) mindiff = 0.;

  /* Mode 1: Each seq becomes own MSA. Easy. */
  if(do_all) {
    ESL_ALLOC(clust, sizeof(int) * (mmsa->nseq));
    ESL_ALLOC(csize, sizeof(int) * (mmsa->nseq));
    nc = 0;
    /* each seq is its own cluster */
    for(i = 0; i < mmsa->nseq; i++) {
      clust[i] = nc++;
      csize[i] = 1;
    }
    printf("# Alignment split into %d clusters; each comprised of exactly 1 sequence\n", nc);
    printf("#\n");
  }
  else { /* Mode 2 or Mode 3 */ 
    /* Create distance matrix and infer tree by single linkage clustering */
    if((status = esl_dst_XDiffMx(mmsa->abc, mmsa->ax, mmsa->nseq, &D)) != eslOK) ESL_FAIL(status, errbuf, "esl_dst_XDiffMx() error, status: %d", status);
    if((status = esl_tree_SingleLinkage(D, &T)) != eslOK)                        ESL_FAIL(status, errbuf, "esl_tree_SingleLinkage() error, status: %d", status);
    if((status = esl_tree_SetTaxaParents(T)) != eslOK)                           ESL_FAIL(status, errbuf, "esl_tree_SetTaxaParentse() error, status: %d", status);
    /*esl_tree_WriteNewick(cfg->ofp, T);*/
    if((status = esl_tree_Validate(T, errbuf) != eslOK)) return status;
    
    /* determine the diff values: 
     * (use: n_child > n, unless n's children are taxa)
     * diff[n] is minimum distance between any taxa (leaf) in left subtree of 
     * n to any taxa in right subtree of n. 
     *
     * EPN, Thu Jan 13 13:27:07 2011:
     * Technically, we don't have to do this, diff values are already
     * stored in T->ld and T->rd using the current esl_tree.c code, 
     * but previously (versions ->1.0.2) we had to calculate diff[] here.
     * I'm leaving it in the code because later code relies on it
     * (see note on rounding of diff values in "Mode 3" comment block below) 
     */
    ESL_ALLOC(diff,  (sizeof(double) * ESL_MAX(1, T->N - 1)));  /* one for each node, avoid 0 malloc */
    for (n = (T->N-2); n >= 0; n--) {
      diff[n]  = T->ld[n]; /* or we could set it to T->rd[n], they're identical */
      diff[n] *= 1000.; 
      diff[n]  = (float) ((int) diff[n]);
      diff[n] /= 1000.; 
      /*printf("diff[n:%d]: %f\n", n, diff[n]);*/
    }
    /*for (n = 0; n < (T->N-1); n++)
      printf("diff[n:%d]: %f\n", n, diff[n]);
      for (n = 0; n < (T->N-1); n++)
      printf("left[n:%d]: %d right[n:%d]: %d\n", n, T->left[n], n, T->right[n]);*/
    
    if(do_mindiff) { /* Mode 2 */
      /* Define clusters that are at least mindiff different
       * from each other. */
      if((status = select_node(T, diff, mindiff, &clust, &nc, &best, errbuf)) != eslOK) return status;
      printf("# Alignment split into %d clusters; each will be used to train a CM.\n", nc);
      printf("# Maximum identity b/t any 2 seqs in different clusters: %.2f\n", (1.-mindiff));
      printf("#\n");
    }
    else { /* Mode 3, do_nc == TRUE, mindiff was set to 0.0 above */
      /* Find the minimum fractional difference (mindiff) that 
       * gives exactly target_nc clusters, also define clusters
       * based on that mindiff, this is all done with find_mindiff(),
       * which does a binary search for mindiff, we're guaranteed to 
       * find exactly target_nc clusters b/c diff values are rounded
       * to nearest 0.001. */
      if(target_nc > (T->N)) target_nc = T->N; /* max num clusters is num seqs */
      if((status = find_mindiff(T, diff, target_nc, &clust, &nc, &mindiff, errbuf)) != eslOK) return status;
      printf("# Alignment split into %d clusters; each will be used to train a CM.\n", nc);
      printf("# Maximum identity b/t any 2 seqs in different clusters: %.2f\n", (1.-mindiff));
      printf("#\n");
    }
    /* Determine the size of each cluster */
    ESL_ALLOC(csize, (sizeof(int) * (nc)));
    esl_vec_ISet(csize, nc, 0);
    for(i = 0; i < mmsa->nseq; i++)
      csize[clust[i]]++;
    
    /*printf("Distance matrix:\n");
      esl_dmatrix_Dump(cfg->ofp, D, NULL, NULL);*/
  }
  
  /* Create one new MSA for each cluster,
   * if(do_orig): keep the original MSA as cmsa[nc] */
  if(do_orig) {
    ESL_ALLOC(cmsa, (sizeof(ESL_MSA *) * (nc+1))); 
    for(m = 0; m < nc; m++) cmsa[m] = NULL;
  }
  else {
    ESL_ALLOC(cmsa, (sizeof(ESL_MSA *) * (nc)));
    for(m = 0; m < nc; m++) cmsa[m] = NULL;
  }
  ESL_ALLOC(useme, (sizeof(int *) * (nc+1)));
  for(m = 0; m <= nc; m++) {
    ESL_ALLOC(useme[m], (sizeof(int)) * mmsa->nseq);
    if(m < nc) esl_vec_ISet(useme[m], mmsa->nseq, FALSE);
    else       esl_vec_ISet(useme[m], mmsa->nseq, TRUE); /* keep all seqs in cmsa[nc]*/
  }
  
  for(i = 0; i < mmsa->nseq; i++)
    if(clust[i] != -1) 
      useme[clust[i]][i] = TRUE;
  ESL_ALLOC(buffer, sizeof(char) * (IntMaxDigits() + 2));  /* IntMaxDigits() returns number of digits in INT_MAX */
  for(m = 0; m < nc; m++) {
    if((status = esl_msa_SequenceSubset(mmsa, useme[m], &(cmsa[m]))) != eslOK) ESL_FAIL(status, errbuf, "MSADivide(), esl_msa_SequenceSubset error, status: %d.", status);
    /* rename the MSA it by adding ".<m+1>" */
    if(cmsa[m]->name == NULL) ESL_FAIL(eslEINCONCEIVABLE, errbuf, "MSADivide(), an msa's name is NULL, shouldn't happen.");
    ndigits  = strlen(cmsa[m]->name);
    ndigits += snprintf(buffer, (IntMaxDigits() + 2), ".%d", (m+1));
    ESL_RALLOC(cmsa[m]->name, tmp, sizeof(char)*(ndigits+1));
    if ((status = esl_strcat(&cmsa[m]->name, -1, buffer, (ndigits+1))) != eslOK) goto ERROR;
    if ((status = esl_strchop(cmsa[m]->name, ndigits)) != eslOK) goto ERROR;
    free(useme[m]);
  }
  if(do_orig) {
    if((status = esl_msa_SequenceSubset(mmsa, useme[nc], &(cmsa[nc]))) != eslOK) ESL_FAIL(status, errbuf, "MSADivide(), esl_msa_SequenceSubset error, status: %d.", status);
  }
  free(useme[nc]);
  free(useme);
  
  if(do_orig) *ret_num_msa = nc+1;
  else        *ret_num_msa = nc;
  *ret_cmsa = cmsa;
  
  if(!do_all) { /* else we didn't allocate these structures */
    esl_tree_Destroy(T);
    esl_dmatrix_Destroy(D);
    free(diff);
    diff = NULL;
  }
  if(clust != NULL)  free(clust);
  if(csize != NULL)  free(csize);
  if(buffer!= NULL)  free(buffer);
  
  return eslOK;
  
 ERROR: 
  if(diff  != NULL) free(diff);
  if(clust != NULL) free(clust);
  if(csize != NULL) free(csize);
  if(buffer!= NULL) free(buffer);
  if(cmsa  != NULL) {
    for(m = 0; m < nc; m++)
      if(cmsa[m] != NULL) esl_msa_Destroy(cmsa[m]);
    free(cmsa);
  }
  return status;
}

/* Function: select_node()
 * EPN, Fri Mar 23 08:48:37 2007 
 * Adapted from SRE's select_node() in maketestset.c originally written
 * for the PROFMARK HMMER benchmark.
 * 
 * 
 * Purpose:  Define clusters of the taxa (seqs) in the tree such
 *           that minimum disparity b/t any 2 seqs in different 
 *           clusters is greater than <mindiff> and the number of
 *           clusters is maximized. <ret_best> is the index of the node
 *           of the tree under which the largest cluster belongs.
 *           <ret_nc> is the number of clusters after clustering, 
 *           <ret_clust> is an array [0..T->N-1] specifying which
 *           cluster each taxa belongs to.
 *           
 *           For high disparities, this cluster may contain all
 *           the sequences, and we'll return the root node (0).
 *
 * Args:    
 * ESL_TREE *T        - the tree
 * double   *diff     - [0..T->N-2]: for each node of the tree, the minimum
 *                      distance (sum of branch lengths) from any taxa (leaf)
 *                      in left subtree to any taxa in right subtree.
 * double    mindiff  - (see description above)
 * int     **ret_clust- [0..T->N-1] cluster number this seq is in, alloc'ed, filled here
 * int      *ret_nc   - number of clusters
 * int      *ret_best - RETURN: index of node of tree under which largest cluster belongs (see Purpose).
 * char     *errbuf   - buffer for error messages
 *
 * Returns: node index (as explained in Purpose)
 */
static int
select_node(ESL_TREE *T, double *diff, double mindiff, int **ret_clust, int *ret_nc, int *ret_best, char *errbuf)
{
  int status;     /* Easel status code */
  ESL_STACK *ns1; /* stack for traversing tree */
  ESL_STACK *ns2; /* another stack for traversing tree */
  int c;	  /* counter for clusters */
  int best;       /* index of current best node */
  int maxsize;    /* size of cluster for best node */
  int n, np;      /* counters over tree nodes */
  int *clust;     /* [1..T->N-1] cluster number this seq is in */

  /*printf("in selec_node mindiff: %f T->N: %d\n", mindiff, T->N);*/
  /* set tree cladesizes if not already set */
  if(T->cladesize == NULL) 
    if((status = esl_tree_SetCladesizes(T)) != eslOK) ESL_FAIL(status, errbuf, "select_node(), esl_tree_SetCladeSizes error, status: %d.", status);

  ESL_ALLOC(clust, (sizeof(int) * T->N));
  esl_vec_ISet(clust, T->N, 0);

  if((ns1 = esl_stack_ICreate()) == NULL) ESL_FAIL(status, errbuf, "select_node(), failed to create a stack, probably out of memory, status: %d.", status);
  if((ns2 = esl_stack_ICreate()) == NULL) ESL_FAIL(status, errbuf, "select_node(), failed to create a stack, probably out of memory, status: %d.", status);

  /* push root on stack to start */
  if((status = esl_stack_IPush(ns1, 0)) != eslOK) ESL_FAIL(status, errbuf, "select_node(), failed to push onto a stack, probably out of memory, status: %d.", status);	
  maxsize  = 0;
  best     = 0;
  c        = 0;
  while (esl_stack_IPop(ns1, &n) != eslEOD) {
    if ((n == 0 || diff[T->parent[n]] > mindiff) &&
	diff[n] <= mindiff) { /* we're at a cluster */
      if (T->cladesize[n] > maxsize) {
	maxsize = T->cladesize[n];
	best = n;
      }
      /* determine all taxa in the clade rooted at n*/
      esl_stack_IPush(ns2, n);	
      while (esl_stack_IPop(ns2, &np) != eslEOD) {
	/*printf("np: %d T->left[np]: %d\n", np, T->left[np]);*/
	if(T->left[np]  <= 0) clust[(-1*T->left[np])]  = c;
	else { if((status = esl_stack_IPush(ns2, T->left[np])) != eslOK) ESL_FAIL(status, errbuf, "select_node(), failed to push onto a stack, probably out of memory, status: %d.", status); }
	if(T->right[np] <= 0) clust[(-1*T->right[np])]  = c;
	else { if((status = esl_stack_IPush(ns2, T->right[np])) != eslOK) ESL_FAIL(status, errbuf, "select_node(), failed to push onto a stack, probably out of memory, status: %d.", status); }
      }
      c++;
    }
    else {		/* we're not a cluster, keep traversing */
      /*printf("n: %d T->left[n]: %d\n", n, T->left[n]);*/
      if(T->left[n]  <= 0) clust[(-1*T->left[n])]  = c++; /* single seq with its own cluster */
      else { if((status = esl_stack_IPush(ns1, T->left[n])) != eslOK) ESL_FAIL(status, errbuf, "select_node(), failed to push onto a stack, probably out of memory, status: %d.", status); }
      if(T->right[n] <= 0) clust[(-1*T->right[n])] = c++; /* single seq with its own cluster */
      else { if((status = esl_stack_IPush(ns1, T->right[n])) != eslOK) ESL_FAIL(status, errbuf, "select_node(), failed to push onto a stack, probably out of memory, status: %d.", status); }
    }
  }
  esl_stack_Destroy(ns1);
  esl_stack_Destroy(ns2);
  *ret_nc = c;
  *ret_clust = clust;
  *ret_best  = best;
  /*printf("nc: %d(%d) best: %d maxsize: %d nc: %d\n\n", *ret_nc, c, best, maxsize, c);
    for(n = 0; n < T->N; n++)
    printf("clust[%d]: %d\n", n, clust[n]);*/
  return eslOK;

 ERROR: 
  if(clust != NULL) free(clust);
  ESL_FAIL(status, errbuf, "select_node(), memory allocation error, status: %d.", status); 
}


/* Function: find_mindiff()
 * EPN, Fri Mar 23 18:59:42 2007
 * 
 * Purpose:  Given a tree resulting from single linkage clustering,
 *           find the min fractional difference (mindiff) that when used to
 *           define clusters (such that no seq in cluster A is less
 *           than mindiff different than any seq in cluster B), 
 *           gives >= target_nc.
 *
 * Args:    
 * ESL_TREE *T        - the tree
 * double   *diff     - [0..T->N-2]: for each node of the tree, the minimum
 *                      distance (sum of branch lengths) from any taxa (leaf)
 *                      in left subtree to any taxa in right subtree.
 * int      target_nc - number of clusters we want
 * int     **ret_clust- [0..T->N-1] cluster number this seq is in, alloc'ed, filled here
 * int      *ret_nc   - number of clusters
 * char     *errbuf   - buffer for error messages
 *
 * Returns: fractional difference (as explained in Purpose)
 */
static float
find_mindiff(ESL_TREE *T, double *diff, int target_nc, int **ret_clust, int *ret_nc, float *ret_mindiff, char *errbuf)
{
  int   status;
  float high       = 1.0;
  float low        = 0.0;
  int   high_nc    = 0;
  /*int   low_nc     = 0;*/
  float mindiff    = 0.5;
  int   curr_nc    = -1;
  int   curr_best  = -1;
  int   keep_going = TRUE;
  float thresh     = 0.001;
  int  *clust      = NULL;

  /* Contract check */
  if(target_nc > T->N) ESL_FAIL(eslEINCOMPAT, errbuf, "find_mindiff(), desired number of clusters is greater than number of seqs in the tree");

  while(keep_going) {
    if(clust != NULL) free(clust);
    if((status = select_node(T, diff, mindiff, &clust, &curr_nc, &curr_best, errbuf)) != eslOK) return status;
    if(curr_nc < target_nc) {
      high       = mindiff;
      high_nc    = curr_nc;
      mindiff   -= (mindiff - low) / 2.;
      if((fabs(high-0.) < thresh) && (fabs(low-0.) < thresh))  keep_going = FALSE; 
      /* stop, high and low have converged at 0. */
      /*printf("LOWER   nc: %d mindiff: %f low: %f high: %f\n", curr_nc, mindiff, low, high);*/
    }
    else {/* curr_nc >= target_nc */
      low        = mindiff;
      /*low_nc     = curr_nc;*/
      mindiff   += (high - mindiff) / 2.;
      if(fabs(high-low) < thresh)  keep_going = FALSE; /* stop, high and low have converged */
      /*printf("GREATER nc: %d mindiff: %f low: %f high: %f\n", curr_nc, mindiff, low, high);*/
    }
  }
  /* it's possible we can't reach our target, if so, set mindiff as minimum value that gives 
   * less than target_nc clusters. */
  if(curr_nc != target_nc) {
    /*printf("targ: %d curr: %d low: %d (%f) high: %d (%f)\n", target_nc, curr_nc, low_nc, low, high_nc, high);*/
    if(high_nc < target_nc) {
      mindiff = high;
      if((status = select_node(T, diff, mindiff, &clust, &curr_nc, &curr_best, errbuf)) != eslOK) return status;
    }
    else
      while(high_nc > target_nc) {
	high += thresh;
	if(high > 1.0)  ESL_FAIL(eslEINCONCEIVABLE, errbuf, "find_mindiff(), mindiff has risen above 1.0");
	mindiff = high;
	if((status = select_node(T, diff, mindiff, &clust, &curr_nc, &curr_best, errbuf)) != eslOK) return status;
	high_nc = curr_nc;
      }
  }
  /*printf("FINAL mindiff: %f\n", mindiff);  */
  *ret_nc    = curr_nc;
  *ret_clust = clust;
  *ret_mindiff = mindiff;

  return eslOK;
}

/* Function: flatten_insert_emissions()
 *
 * Purpose:  Set the insert emission *probabilities* of a CM to it's 
 *           null model probabilities. Subsequently in CMLogoddsify(),
 *           all insert emissions scores will become 0.0 bits.
 *           This option is called by default for all CMs unless --iins
 *           was enabled on the command line. It is impt that if we're
 *           going to zero insert scores, we do it within the CM file 
 *           (as opposed to previous versions of infernal which allowed us 
 *            to zero inserts with cmsearch, for example), because now we
 *           have E-values and if a Gumbel is fit to a CM with zeroed 
 *           inserts or with informative inserts, those insert scores should
 *           never change as long as that Gumbel is used.
 * 
 * Returns: eslOK on success.
 */
int
flatten_insert_emissions(CM_t *cm)
{
  int v;

  /* Contract check */
  if(cm->abc  == NULL) cm_Fail("flatten_insert_emissions(), cm->abc is NULL.\n");
  if(cm->null == NULL) cm_Fail("flatten_insert_emissions(), cm->null is NULL.\n");

  esl_vec_FNorm(cm->null, cm->abc->K);
  for (v = 0; v < cm->M; v++) {
    if(cm->sttype[v] == IL_st || cm->sttype[v] == IR_st) {
      esl_vec_FSet(cm->e[v], (cm->abc->K * cm->abc->K), 0.); /* zero them out */
      esl_vec_FCopy(cm->null, cm->abc->K, cm->e[v]); /* overwrite first cm->abc->K values (rest are irrelevant for non-MP states) with cm->null */
    }
  }
  return eslOK;
}

/* Function: print_refine_column_headings()
 * Date:     EPN, Fri Feb 29 10:36:03 2008
 *
 * Purpose:  Print column headings for tabular output of refine_msa() to 
 *           output file (stdout unless -o). 
 *
 * Returns:  eslOK on success
 */
static void
print_refine_column_headings(const ESL_GETOPTS *go, const struct cfg_s *cfg)
{
  fprintf(cfg->ofp, "#\n");
  fprintf(cfg->ofp, "# %-5s %-13s %10s\n", "iter",  "bit score sum", "fract diff");
  fprintf(cfg->ofp, "# %-5s %-13s %10s\n", "-----", "-------------", "----------");
  return;
}

/* Function: dump_emission_info()
 * Date:     EPN, Wed Jul  9 14:47:51 2008
 *
 * Purpose:  Dump information on the emissions (singlets and base pairs) in the model.
 *
 * Returns:  eslOK on success, eslEMEM and fills errbuf on memory allocation error
 */
static int
dump_emission_info(FILE *fp, CM_t *cm, char *errbuf)
{
  int status;
  int nd, v;
  int i = 0;
  int ab, a, b;
  float tsc, esc;
  float bpsc, lsc, rsc;
  float tlsc, trsc, tbpsc, tdiffsc;
  CMEmitMap_t *emap;
  float *lme = NULL;
  float *rme = NULL;

  ESL_ALLOC(lme, sizeof(float) * cm->abc->K);
  ESL_ALLOC(rme, sizeof(float) * cm->abc->K);

  emap = CreateEmitMap(cm);
  esc  = tsc  = 0.;
  tlsc = trsc = tbpsc = tdiffsc = 0.;

  fprintf(fp, "# %5s  %3s  %5s  %5s  %5s  %1s  %7s\n", "idx",   "L/R",   "v",     "nd",    "pos",   "a",  "sc");
  fprintf(fp, "# %5s  %3s  %5s  %5s  %5s  %1s  %7s\n", "-----", "---",   "-----", "-----", "-----", "-",  "-------");

  /* singlet section */
  for (v = 0; v < cm->M; v++) { 
    if(cm->stid[v] == MATL_ML) { 
      i++;
      nd = cm->ndidx[v];
      esc = 0.;
      for(a = 0; a < cm->abc->K; a++) { 
	esc += cm->e[v][a] * cm->esc[v][a];
      }
      a = esl_vec_FArgMax(cm->esc[v], cm->abc->K);
      fprintf(fp, "  %5d  %3s  %5d  %5d  %5d  %c  %7.3f\n", i, "L", v, nd, emap->lpos[nd], cm->abc->sym[a], esc);
      tsc += esc;
    }
    if(cm->stid[v] == MATR_MR) { 
      i++;
      nd = cm->ndidx[v];
      esc = 0.;
      for(a = 0; a < cm->abc->K; a++) { 
	esc += cm->e[v][a] * cm->esc[v][a];
      }
      a = esl_vec_FArgMax(cm->esc[v], cm->abc->K);
      fprintf(fp, "  %5d  %3s  %5d  %5d  %5d  %c  %7.3f\n", i, "R", v, nd, emap->rpos[nd], cm->abc->sym[a], esc);
      tsc += esc;
    }
  }
  fprintf(fp, "# %5s  %3s  %5s  %5s  %5s  %1s  %7s\n", "-----", "---",   "-----", "-----", "-----", "-",  "-------");
  fprintf(fp, "# total  %3s  %5s  %5s  %5s  %1s  %7.3f\n", "-",   "-",     "-",    "-",   "-",  tsc);
  fprintf(fp, "#\n");
  fprintf(fp, "//\n");
  fprintf(fp, "#\n");

  /* base pair section */
  fprintf(fp, "# %5s  %5s  %5s  %5s  %5s  %2s  %7s  %7s  %7s  %7s\n", "idx",   "v",     "nd",    "lpos", "rpos",   "ab", "bpsc",    "marglsc", "margrsc", "bpdiff");
  fprintf(fp, "# %5s  %5s  %5s  %5s  %5s  %2s  %7s  %7s  %7s  %7s\n", "-----", "-----", "-----", "-----", "-----", "--", "-------", "-------", "-------", "-------");

  i = 0;
  for (v = 0; v < cm->M; v++) { 
    if(cm->sttype[v] == MP_st) { 
      i++;
      nd = cm->ndidx[v];
      bpsc = lsc = rsc = 0.;
      esl_vec_FSet(lme, cm->abc->K, 0.);
      esl_vec_FSet(rme, cm->abc->K, 0.);
      for(a = 0; a < cm->abc->K; a++) { 
	for(b = 0; b < cm->abc->K; b++) { 
	  ab = (a * cm->abc->K) + b;
	  bpsc   += cm->e[v][ab] * cm->esc[v][ab];
	  lme[a] += cm->e[v][ab];
	  rme[b] += cm->e[v][ab];
	}
      }
      lsc = 0.;
      rsc = 0.;
      for(a = 0; a < cm->abc->K; a++) { 
	lsc += lme[a] * cm->lmesc[v][a];
	rsc += rme[a] * cm->rmesc[v][a];
      }

      ab = esl_vec_FArgMax(cm->esc[v], (cm->abc->K * cm->abc->K));
      a  = ab / cm->abc->K;
      b  = ab % cm->abc->K;
      fprintf(fp, "  %5d  %5d  %5d  %5d  %5d  %c%c  %7.3f  %7.3f  %7.3f  %7.3f\n", i, v, nd, emap->lpos[nd], emap->rpos[nd], cm->abc->sym[a], cm->abc->sym[b], 
	      bpsc, lsc, rsc, (bpsc - (lsc+rsc)));
      tlsc += lsc;
      trsc += rsc;
      tbpsc += bpsc;
      tdiffsc += bpsc - (lsc + rsc);
    }
  }
  fprintf(fp, "# %5s  %5s  %5s  %5s  %5s  %2s  %7s  %7s  %7s  %7s\n", "-----", "-----", "-----", "-----", "-----", "--", "-------", "-------", "-------", "-------");
  fprintf(fp, "# total  %5s  %5s  %5s  %5s  %2s  %7.3f  %7.3f  %7.3f  %7.3f\n", "-", "-", "-", "-", "-", tbpsc, tlsc, trsc, tdiffsc);
      
  FreeEmitMap(emap);
  if(lme != NULL) free(lme);
  if(rme != NULL) free(rme);
  return eslOK;

 ERROR:
  ESL_FAIL(status, errbuf, "out of memory when trying to output emission information");
  return status; /* NEVER REACHED */
}


/* Function: p7_prior_Read()
 * Incept:   EPN, Tue Nov 16 13:44:35 2010
 *
 * Purpose:  Input a p7 prior from an open stream
 *           (probably an open file).
 * 
 * Returns:  A prior <pri>. NULL if an error occurs.
 */
P7_PRIOR *
cm_p7_prior_Read(FILE *fp) 
{
  P7_PRIOR *pri = NULL;
  int        status;
  ESL_FILEPARSER *efp = NULL;

  ESL_ALLOC(pri, sizeof(P7_PRIOR));
  pri->tm = pri->ti = pri->td = pri->em = pri->ei = NULL;

  if ((efp = esl_fileparser_Create(fp)) == NULL) goto ERROR;
  esl_fileparser_SetCommentChar(efp, '#');

  /* Transition section: 3 sets of transitions out of match, out of insert, and out of delete */
  if (esl_mixdchlet_Read(efp, &(pri->tm)) != eslOK) goto ERROR;
  if (esl_mixdchlet_Read(efp, &(pri->ti)) != eslOK) goto ERROR;
  if (esl_mixdchlet_Read(efp, &(pri->td)) != eslOK) goto ERROR;

  /* Emission section: match emissions, then insert emissions */
  if (esl_mixdchlet_Read(efp, &(pri->em)) != eslOK) goto ERROR;
  if (esl_mixdchlet_Read(efp, &(pri->ei)) != eslOK) goto ERROR;

  esl_fileparser_Destroy(efp);

  return pri;
  
 ERROR: 
  if(efp != NULL) esl_fileparser_Destroy(efp);
  if(pri != NULL) p7_prior_Destroy(pri);
  return NULL;
}


/* Function: dump_cm_occupancy_values()
 * Date:     EPN, Tue Jul 17 19:53:06 2018 [Benasque]
 *
 * Purpose: Calculate and dump CM occupancy values, the expected
 *          number of times each CM state is entered.
 *
 * Returns: void
 */
static void
dump_cm_occupancy_values(FILE *fp, CM_t *cm)
{
  double *psi; /* expected num times each state visited in HMM*/
  int     v;

  psi = cm_ExpectedStateOccupancy(cm);

  fprintf(fp, "# model_name: %s\n", cm->name);
  fprintf(fp, "# number_of_states: %d\n", cm->M);
  fprintf(fp, "# columns: <state_idx> <state_expected_occupancy>\n");
  for(v = 0; v < cm->M; v++) { 
    fprintf(fp, "%d %.5f\n", v, psi[v]);
  }
  fprintf(fp, "//\n");

  free(psi);

  return;
}

/* Function: dump_cp9_occupancy_values()
 * Date:     EPN, Tue Jul 17 19:22:57 2018 [Benasque]
 *
 * Purpose: Calculate and dump ML CP9 HMM occupancy values, the
 *          expected number of times each state is entered.
 *
 * Returns: void
 */
static void
dump_cp9_occupancy_values(FILE *fp, char *name, CP9_t *cp9)
{
  int        k;
  double   **phi;     /* expected num times each state visited in HMM*/

  fill_phi_cp9(cp9, &phi, 1, FALSE);

  fprintf(fp, "# model_name: %s\n", name);
  fprintf(fp, "# number_of_nodes: %d\n", cp9->M);
  fprintf(fp, "# columns: <node_idx> <expected_occupancy_match> <expected_occupancy_insert> <expected_occupancy_delete>\n");
  for(k = 0; k <= cp9->M; k++) { 
    fprintf(fp, "%d %.5f %.5f %.5f\n", k, phi[k][HMMMATCH], phi[k][HMMINSERT], phi[k][HMMDELETE]);
  }
  fprintf(fp, "//\n");

  for(k = 0; k <= cp9->M; k++) free(phi[k]);
  free(phi);

  return;
}

/* Function: dump_fp7_occupancy_values()
 * Date:     EPN, Tue Jul 17 19:22:57 2018 [Benasque]
 *
 * Purpose: Calculate and dump filter P7 HMM occupancy values, the
 *          expected number of times each CM state is entered.
 *
 * Returns: void
 */
static void
dump_fp7_occupancy_values(FILE *fp, char *name, P7_HMM *p7)
{
  int       status;
  int        k;
  float     *mocc = NULL;
  float     *iocc = NULL;

  ESL_ALLOC(mocc, sizeof(float) * (p7->M+1));
  ESL_ALLOC(iocc, sizeof(float) * (p7->M+1));

  if (p7_hmm_CalculateOccupancy(p7, mocc, iocc) != eslOK) cm_Fail("Error in p7_hmm_CalculateOccupancy()");

  fprintf(fp, "# model_name: %s\n", name);
  fprintf(fp, "# number_of_nodes: %d\n", p7->M);
  fprintf(fp, "# columns: <node_idx> <expected_occupancy_match> <expected_occupancy_insert> <expected_occupancy_delete>\n");
  for(k = 0; k <= p7->M; k++) { 
    fprintf(fp, "%d %.5f %.5f %.5f\n", k, mocc[k], iocc[k], 1. - mocc[k]);
  }
  fprintf(fp, "//\n");

  free(mocc);
  free(iocc);

  return;
  
 ERROR:
  cm_Fail("memory allocation error.");
  return; /* NEVERREACHED */
}
