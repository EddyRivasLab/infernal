/* cmalign: align sequences to a CM.
 * 
 * EPN, Fri Dec 30 10:13:34 2011 [Updated for v1.1]
 * SRE, Thu Jul 25 11:28:03 2002 [St. Louis]
 */

#include <esl_config.h>
#include <p7_config.h>
#include "config.h"	

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <float.h>
#include <limits.h>
#include <inttypes.h>
#include <math.h>
#include <stdarg.h>

#include "easel.h"		/* general seq analysis library   */
#include "esl_alphabet.h"
#include "esl_dsq.h"
#include "esl_getopts.h"		
#include "esl_mpi.h"
#include "esl_msa.h"
#include "esl_msafile.h"
#include "esl_msafile2.h"
#include "esl_msaweight.h"
#include "esl_random.h"		
#include "esl_sq.h"		
#include "esl_sqfile.h"
#include "esl_stack.h"
#include "esl_sse.h"
#include "esl_stopwatch.h"
#include "esl_vectorops.h"
#include "esl_wuss.h"

#ifdef HAVE_MPI
#include "mpi.h"
#include "esl_mpi.h"
#endif /*HAVE_MPI*/

#ifdef HMMER_THREADS
#include <unistd.h>
#include "esl_threads.h"
#include "esl_workqueue.h"
#endif /*HMMER_THREADS*/

#include "hmmer.h"

#include "infernal.h"

/* Max number of sequences per tmp alignment, if seq file exceeds
 * either of these, final output alignment will be in 1 line/seq Pfam
 * format. Max number of residues is about eslSQFILE_BLOCK_MAXRES from
 * esl_sqfile.h, currently (1024 * 1024): esl_sqfile_ReadBlock() stops
 * after the sequence that reaches it.
 */
#define CMALIGN_MAX_NSEQ  10000  /* 10k sequences, average parsetree is 25 bytes/position this means ~250Mb for all parsetrees */

#define DEBUGSERIAL 0
#define DEBUGMPI    0

/* Brief 26_0526-017 (Part A): scale-aware default for the IBV D&C base-case slab
 * on the --hmm --p7ibv path. When the user has NOT set --p7ibv-base-slab,
 * the deriver otherwise picks the adaptive 256 MB-capped slab, which is
 * far above the memory knee at common scale (brief 26_0526-015: base_slab 1024 for
 * norovirus, 372 for sars). Brief 26_0526-015's sweep showed base_slab ~= 64 is the
 * memory knee at common scale (norovirus 237->70 MB, sars 476->265 MB for
 * ~+0.4-1.6 s wall) AND is at/below the adaptive value at genome scale
 * (HSV adaptive ~72, and 64 is below the matrix peak so peak RSS is
 * unchanged there). A flat 64 default is therefore robust across scales.
 * The deriver's OUTPUT is byte-invariant to base_slab (brief 26_0526-017 gate A1),
 * so this is a silent memory-only default; an explicit --p7ibv-base-slab
 * overrides it. */
#define HMM_P7IBV_KNEE_BASE_SLAB 64

typedef struct {
#ifdef HMMER_THREADS
  ESL_WORK_QUEUE   *queue;
#endif /*HMMER_THREADS*/
  CM_t             *cm;          /* a covariance model */
  CM_ALNDATA      **dataA;       /* array of CM_ALNDATA objects with ptrs to sqs, parsetrees, scores */
  int               n;           /* size of outdataA   */
  float             mxsize;      /* max size (Mb) of allowable DP mx */
  int               pass_idx;    /* pipeline pass index, controls truncation bit sc penalty */
  ESL_STOPWATCH    *w;           /* stopwatch for timing stages (band calc, alignment) */
  ESL_STOPWATCH    *w_tot;       /* stopwatch for timing total time for processing 1 seq */
  /* HMM-only alignment fields (--hmm mode, used by hmm_pipeline_thread) */
  struct hmm_aligner_s *ha;       /* this thread's HMM-only aligner (NULL if not --hmm) */
  P7_TRACE        **hmm_tr;       /* shared trace array for the current block; worker writes tr[seqidx] (NULL if not --hmm) */
  float            *hmm_st;       /* shared score-table values, HMMST_N per seq; worker writes its seq's (NULL if not --hmm) */
} WORKER_INFO;

/* HMM_ALIGNER: what hmm_align_one() needs to align one sequence in
 * HMM-only mode (--hmm, explicit or auto-switched). The serial path,
 * each thread and each MPI worker has its own (brief 26_0821-192).
 */
typedef struct hmm_aligner_s {
  CM_t       *cm;            /* the CM: cm->fp7 for the IBV/kmerchain band derivers and the no-parse retry; read-only */
  P7_HMM     *hmm;           /* cm->mlp7, the HMM we align to; read-only */
  P7_BG      *bg;            /* null model: Tgm configuration and the reported bit score */
  P7_PROFILE *gm;            /* profile, reconfigured for each sequence's length */
  P7_GMX     *gx;            /* full Viterbi matrix, created when first needed */
  P7_GMX     *gxf;           /* --hmmnoband Forward matrix, created when first needed */
  P7_GMX     *gxb;           /* --hmmnoband Backward matrix, created when first needed */
  int         do_hmmvit;     /* TRUE for --hmmvit: Viterbi trace */
  int         do_hmmnoband;  /* TRUE for --hmmnoband: unbanded optimal accuracy */
  int         do_p7ibv;      /* TRUE for --p7ibv: banded OA in IBV D&C bands */
  int         do_padplus;    /* TRUE if --p7padplus was typed (any value, incl. the default): Viterbi-trace bands are padded as --p7band pads them */
  int         do_trunc;      /* TRUE if CM_ALIGN_TRUNC: Tgm profile and truncation-aware band derivers */
  int         ibv_delta;     /* --p7ibv-delta, milli-bits */
  int         ibv_base_slab; /* IBV D&C base-case slab (brief 26_0526-017 knee unless --p7ibv-base-slab) */
  double      mxsize;        /* --mxsize, Mb */
} HMM_ALIGNER;

#define ACCOPTS      "--hbanded,--nonbanded,--p7band"         /* Exclusive choice for acceleration or not */
#define ALGOPTS      "--cyk,--optacc,--sample"               /* Exclusive choice for algorithm */
/* Options that need CM alignment, so HMM-only alignment can't honor them
 * (brief 26_0821-192). One table (brief 26_0821-193) drives all three
 * uses: Easel's incompatibilities of --hmm (hmm_incompat_list(), set in
 * process_commandline()), and hmm_cm_method_option() and
 * hmm_cm_only_option(), which apply them to a 0-basepair CM switched to
 * HMM-only alignment by default:
 *   HMMOPT_CM_METHOD: a CM alignment method with no HMM-only counterpart;
 *     keeps a 0-basepair CM on CM alignment (--hbanded only if typed, as
 *     it is on by default).
 *   HMMOPT_CM_ONLY: output from a CM parse tree or the CM's structure,
 *     and tuning of the CM's bands and engines; an error.
 * --cyk and --nonbanded have HMM-only meanings (hmm_map_method_options()).
 * The order of each kind is the order in which they are reported.
 */
#define HMMOPT_CM_METHOD 0
#define HMMOPT_CM_ONLY   1
static const struct { char *name; int kind; } hmm_cm_opts[] = {
  { "--sample",            HMMOPT_CM_METHOD },
  { "--small",             HMMOPT_CM_METHOD },
  { "--ckpt",              HMMOPT_CM_METHOD },
  { "--p7band",            HMMOPT_CM_METHOD },
  { "--hbanded",           HMMOPT_CM_METHOD },
  { "--tfile",             HMMOPT_CM_ONLY   },
  { "--elfile",            HMMOPT_CM_ONLY   },
  { "--bpstatus",          HMMOPT_CM_ONLY   },
  { "--bpcons",            HMMOPT_CM_ONLY   },
  { "--bpcov",             HMMOPT_CM_ONLY   },
  { "--tau",               HMMOPT_CM_ONLY   },
  { "--fixedtau",          HMMOPT_CM_ONLY   },
  { "--maxtau",            HMMOPT_CM_ONLY   },
  { "--no-mxesc",          HMMOPT_CM_ONLY   },
  { "--no-mxesc-fixedtau", HMMOPT_CM_ONLY   },
  { "--ckpt-cykbands",     HMMOPT_CM_ONLY   },
  { NULL,                  0                }
};
#if defined (HMMER_THREADS) && defined (HAVE_MPI)
#define CPUOPTS     "--mpi"
#define MPIOPTS     "--cpu"
#else
#define CPUOPTS     NULL
#define MPIOPTS     NULL
#endif

static ESL_OPTIONS options[] = {
  /* name                   type       default env          range    toggles         reqs         incomp  help  docgroup*/
  { "-h",            eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "show brief help and exit",                           1 },
  { "--version",     eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "show version info and exit",                         1 },
  { "-o",         eslARG_OUTFILE,        NULL, NULL,        NULL,       NULL,        NULL,          NULL, "output the alignment to file <f>, not stdout",       1 },
  { "-g",            eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "configure CM for global alignment [default: local]", 1 },
  { "--devhelp",     eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "show list of otherwise hidden developer/expert options", 1 },
  /* options controlling the alignment algorithm */
  { "--optacc",      eslARG_NONE,   "default", NULL,        NULL,    ALGOPTS,        NULL,     "--small", "use the Holmes/Durbin optimal accuracy algorithm",                2 },
  { "--cyk",         eslARG_NONE,       FALSE, NULL,        NULL,    ALGOPTS,        NULL,          NULL, "use the CYK algorithm",                                           2 },
  { "--sample",      eslARG_NONE,       FALSE, NULL,        NULL,    ALGOPTS,        NULL,     "--small", "sample alignment of each seq from posterior distribution",        2 },
  { "--seed",         eslARG_INT,       "181", NULL,      "n>=0",       NULL,  "--sample",          NULL, "w/--sample, set RNG seed to <n> (if 0: one-time arbitrary seed)", 2 },
  { "--notrunc",     eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "do not use truncated alignment algorithm",                        2 },
  { "--trbonus",     eslARG_REAL,       "4.0", NULL,     "x>=0.",       NULL,        NULL,   "--notrunc", "favor full-length over truncated alignment by <x> bits (0: v1.1)", 2 },
  { "--hmm",         eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,         NULL, "align with the p7 HMM only, no CM; -g acts only w/--notrunc",    2 },
  { "--hmmvit",      eslARG_NONE,       FALSE, NULL,        NULL,       NULL,   "--hmm", "--hmmnoband", "w/--hmm, use Viterbi traces (faster, less accurate)",               2 },
  { "--hmmnoband",   eslARG_NONE,       FALSE, NULL,        NULL,       NULL,   "--hmm",   "--hmmvit", "w/--hmm, do not use p7 bands for OA alignment",                  2 },
  { "--nohmm",       eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,        "--hmm", "align 0-basepair CMs with the CM, not the HMM (for CM-only opts)",  2 },
  /* options affecting speed and memory */
  { "--hbanded",     eslARG_NONE, "default: CLEN<1000", NULL, NULL, ACCOPTS,        NULL,                     NULL, "accelerate using CM plan 9 HMM derived bands", 3 },
  { "--tau",         eslARG_REAL,      "1e-6", NULL, "1e-18<x<1",       NULL,        NULL,            "--nonbanded", "set tail loss prob for HMM bands to <x>",                    3 },
  { "--mxsize",      eslARG_REAL,    "1024.0", NULL,      "x>0.",       NULL,        NULL,                     NULL, "set maximum allowable DP matrix size to <x> Mb",             3 },
  { "--fixedtau",    eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,            "--nonbanded", "do not adjust tau (tighten bands) until mx < limit", 3 },
  { "--maxtau",      eslARG_REAL,      "0.05", NULL,   "0<x<0.5",       NULL,        NULL, "--fixedtau,--nonbanded", "set max tau <x> when tightening HMM bands",                  3 },
  { "--nonbanded",   eslARG_NONE,       FALSE, NULL,        NULL,    ACCOPTS,        NULL,                     NULL, "do not use HMM bands for faster alignment",                  3 },
  { "--p7band",      eslARG_NONE,       FALSE, NULL,        NULL,    ACCOPTS,        NULL,                     NULL, "use p7 HMM-derived bands for faster alignment",              3 },
  { "--p7padplus",    eslARG_INT,        "10", NULL,      "n>=0",       NULL,        NULL,                     NULL, "add <n> to every per-node p7 band pad (w/--p7band, --p7kmerchain)", 7 },
  { "--p7ibv",       eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,            NULL, "F+B-derived bands, w/--p7band or --hmm [--hmm default: CLEN<=4000]", 3 },
  { "--p7ibv-delta",  eslARG_INT,     "20000", NULL,      "n>=0",       NULL,         NULL,              NULL, "F+B band score margin, in milli-bits",                                       7 },
  { "--p7ibv-mode",  eslARG_STRING, "delta", NULL,        NULL,       NULL,         NULL,              NULL, "IBV band mode: delta|fixed|hybrid",             7 },
  { "--p7ibv-width", eslARG_INT,       "20", NULL,      "n>=0",       NULL,         NULL,              NULL, "fixed-width pad W around argmax-k pin (fixed/hybrid)",       7 },
  { "--p7ibv-mem",   eslARG_NONE,       FALSE, NULL,        NULL,       NULL,         NULL,              NULL, "w/--p7ibv, O(M log L)-memory D&C band deriver (always w/--hmm)",                 3 },
  { "--p7ibv-base-slab", eslARG_INT,      "0", NULL,      "n>=0",       NULL,          NULL,              NULL, "D&C base-case slab size; 0=auto (mem-capped)",               7 },
  { "--p7kmerchain", eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL, "--p7ibv", "k-mer seed+chain bands, w/--p7band or --hmm [default: CLEN>4000]", 3 },
  { "--p7cp9env",    eslARG_NONE,       FALSE, NULL,        NULL,       NULL,  "--p7band", "--p7ibv,--p7kmerchain", "CP9 max-sum envelope bands, w/--p7band [default: CLEN 1000-4000]", 3 },
  { "--p7cp9env-delta",  eslARG_INT,  "20000", NULL,      "n>=0",       NULL, "--p7cp9env",                    NULL, "CP9 envelope score margin, in milli-bits",                   7 },
  { "--p7cp9env-taucap", eslARG_REAL, "0.001", NULL,  "0<=x<0.5",       NULL, "--p7cp9env",                    NULL, "w/--p7cp9env, soft cap on tau tightening [0: none]",         7 },
  { "--p7kmerchain-ramp",  eslARG_NONE,  FALSE, NULL,        NULL,       NULL, "--p7kmerchain",                   NULL, "kmerchain: interpolated ramp between anchors, not flat band", 7 },
  { "--p7kmerchain-alpha", eslARG_REAL, "0.75", NULL,      "x>=0",       NULL, "--p7kmerchain-ramp",              NULL, "kmerchain ramp-slack alpha [default 0.75]",       7 },
  { "--p7kmerchain-mink", eslARG_INT,      "0", NULL,      "n>=0",       NULL,        NULL,                     NULL, "gate kmerchain if no exact match is >= <n> nt [default 0=off]", 7 },
  { "--p7kmerchain-mgate", eslARG_INT,     "0", NULL,      "n>=0",       NULL,        NULL,                     NULL, "gate kmerchain if M < <n> [default 0=off]",          7 },
  { "--p7kmerchain-fbvit", eslARG_NONE, FALSE, NULL,  NULL,       NULL, "--p7kmerchain",   "--p7kmerchain-fbibv", "gate fallback uses old Vit-trace band, not native CP9",           7 },
  { "--p7kmerchain-fbibv", eslARG_NONE, FALSE, NULL,  NULL,       NULL, "--p7kmerchain",   "--p7kmerchain-fbvit", "chain=NONE fallback uses --p7ibv D&C bands, not native CP9", 7 },
  { "--cykbands",    eslARG_NONE,       FALSE, NULL,        NULL,       NULL,   "--p7band",                    NULL, "run CYK pre-pass and tighten bands before Inside/Outside",   7 },
  { "--cykpad",       eslARG_INT,         "2", NULL,      "n>=0",       NULL,  "--cykbands",                   NULL, "pad <n> for parsetree band tightening [default 2]",  7 },
  { "--no-cykbands-dnc", eslARG_NONE,   FALSE, NULL,        NULL,       NULL,  "--cykbands",                   NULL, "disable size-conditional D&C-CYK fallback for --cykbands pre-pass",    7 },
  { "--dump-bands",    eslARG_OUTFILE,     NULL, NULL,        NULL,       NULL,   "--p7band",                    NULL, "dump per-(state,j) band TSV to <f> before cm_AlignHB",      7 },
  { "--small",       eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,                "--mxsize", "use small memory divide and conquer (d&c) algorithm",       3 },  /* for --small, required opts are enforced below */
  /* docgroup 7 (developer options, --devhelp only): the tuning and diagnostic
   * options above, and the ones below, are not in user-facing -h output (brief
   * 26_0821-171; --ckpt was in the unprinted docgroup 6 since brief 26_0430-303).
   * --ckpt's hard-force semantics are unchanged -- dev-only, not "prefer";
   * --no-mxesc's incompat list (below) is deliberately left untouched, see brief
   * 26_0430-303. */
  { "--ckpt",        eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,"--cyk,--sample,--nonbanded,--small", "use checkpointed sqrt(M)-memory HMM-banded optacc engines", 7 },
  { "--devdiag",     eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "show developer stage/band diagnostics on stderr", 7 },
  { "--no-mxesc",    eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,     "--ckpt,--small,--nonbanded", "disable --mxsize engine auto-escalation", 7 },
  { "--no-mxesc-fixedtau", eslARG_NONE, FALSE, NULL,        NULL,       NULL,        NULL,     "--ckpt,--small,--nonbanded", "restore the p7-banded CP9 F/B tau-ratchet (fixed-tau is the default)", 7 },
  { "--ckpt-cykbands", eslARG_NONE,     FALSE, NULL,        NULL,       NULL,        NULL,                          NULL, "tighten --ckpt-tier pass-2 bands from the pass-1 CYK parsetree", 7 },
  /* options controlling optional output */
  { "--sfile",    eslARG_OUTFILE,        NULL, NULL,        NULL,       NULL,        NULL,          NULL, "dump alignment score information to file <f>",            4 },
  { "--tfile",    eslARG_OUTFILE,        NULL, NULL,        NULL,       NULL,        NULL,          NULL, "dump individual sequence parsetrees to file <f>",         4 },
  { "--ifile",    eslARG_OUTFILE,        NULL, NULL,        NULL,       NULL,        NULL,          NULL, "dump information on per-sequence inserts to file <f>",    4 },
  { "--elfile",   eslARG_OUTFILE,        NULL, NULL,        NULL,       NULL,        NULL,          "-g", "dump information on per-sequence EL inserts to file <f>", 4 },
  /* other expert options */
  { "--mapali",    eslARG_INFILE,        NULL, NULL,        NULL,       NULL,        NULL,          NULL, "include alignment in file <f> (same ali that CM came from)", 5 },
  { "--mapstr",      eslARG_NONE,        NULL, NULL,        NULL,       NULL,  "--mapali",          NULL, "include structure (w/pknots) from <f> from --mapali <f>",    5 },
  { "--noss",        eslARG_NONE,        NULL, NULL,        NULL,       NULL,  "--mapali",    "--mapstr", "cmbuild --noss option was used w/aln from --mapali <f>",     5 },
  { "--informat",  eslARG_STRING,        NULL, NULL,        NULL,       NULL,        NULL,          NULL, "assert <seqfile> is in format <s>: no autodetection",        5 },
  { "--outformat", eslARG_STRING, "Stockholm", NULL,        NULL,       NULL,        NULL,          NULL, "output alignment in format <s>",                             5 },
  { "--dnaout",      eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "output alignment as DNA (not RNA) sequence data",            5 },
  { "--noprob",      eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "do not include posterior probabilities in the alignment",    5 },
  { "--matchonly",   eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "include only match columns in output alignment",             5 },
  { "--miss",        eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "mark seqs w/terminal gaps as fragments w/missing (~) chars", 5 },
  { "--bpstatus",    eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "add per-seq #=GR PS (pair status) annotation",               5 },
  { "--bpcons",      eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "add #=GC bp_cons family base-pair conservation annotation",   5 },
  { "--bpcov",       eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "add #=GC bp_cov family base-pair covariation (MI) annotation", 5 },
  { "--ileaved",     eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL, "--outformat","force output in interleaved Stockholm format",                5 },
  { "--flanktoins",  eslARG_REAL,        NULL, NULL,   "0<x<0.4",       NULL,"--flankselfins",      NULL, "change transition probs into ROOT_IL/IR to <x> (e.g. 0.1)",  5 }, 
  { "--flankselfins",eslARG_REAL,        NULL, NULL,   "0<x<0.9",       NULL,"--flanktoins",        NULL, "change self transit probs for ROOT_IL/IR to <x> (e.g. 0.8)", 5 }, 
  { "--regress",  eslARG_OUTFILE,        NULL, NULL,        NULL,       NULL, "--ileaved",    "--mapali", "save regression test data to file <f>",                      5 }, 
  { "--verbose",     eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "report extra information; mainly useful for debugging",      5 },
  /*{ "--noannot",   eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "do not add cmalign execution annotation to the alignment",   5 },*/
#ifdef HMMER_THREADS 
  { "--cpu",          eslARG_INT,      CMNCPU, "INFERNAL_NCPU","n>=0",  NULL,        NULL,       CPUOPTS, "number of parallel CPU workers to use for multithreads",     5 },
#endif
#ifdef HAVE_MPI
  { "--mpi",         eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,       MPIOPTS, "run as an MPI parallel program",                             5 },  
  { "--stall",       eslARG_NONE,       FALSE, NULL,        NULL,       NULL,        NULL,          NULL, "arrest after start: for debugging MPI under gdb",            5 },  
#endif
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};

struct cfg_s {
  char            *cmfile;      /* name of input CM file  */ 
  char            *sqfile;	/* name of sequence file  */ 
  CM_FILE         *cmfp;	/* open input CM file stream       */
  ESL_SQFILE      *sqfp;        /* open sequence input file stream */
  ESL_ALPHABET    *abc;         /* alphabet for input */
  ESL_ALPHABET    *abc_out;     /* alphabet for output */
  int              infmt;       /* input alignment format */
  int              outfmt;      /* output alignment format */
  int              be_verbose;  /* TRUE if --verbose used */
  int              do_oneblock; /* TRUE to force output of full alignment 
				 * in one block, if input file is really big,
				 * we'll fail and tell the user to pick a
				 * different format.
				 */
  /* mpi */
  int              do_mpi;      
  int              my_rank;
  int              nproc;
  int              do_stall;    /* TRUE to stall the program until gdb attaches */

  /* Masters only */
  FILE            *tmpfp;	/* the temporary output file where alignments are initially written if !do_oneblock */
  FILE            *ofp;	        /* output file where alignments are ultimately written (default is stdout) */
  FILE            *tfp;         /* optional output for parsetrees  */
  FILE            *ifp;	        /* optional output for insert info */
  FILE            *efp;	        /* optional output for EL insert info */
  FILE            *sfp;         /* optional output for alignment scores */
  FILE            *rfp;         /* optional output for --regress alignment */

  CM_BPCONS_ACC   *bpcons_acc;  /* cross-block #=GC bp_cons/bp_cov accumulator, non-NULL
				 * only while building a multi-block (merge) alignment under
				 * --bpcons or --bpcov; NULL otherwise. Created on the first
				 * merge block, consumed/destroyed in create_and_output_final_msa(). */
};

static char usage[]  = "[-options] <cmfile> <seqfile>";
static char banner[] = "align sequences to a CM";

/* brief 26_0628-047: shared kmer-gate (M-gate/N-gate/no-anchor) fallback deriver,
 * used by all 3 kmerchain call sites below (serial, threaded
 * worker, MPI worker) in place of the old hardcoded p7_Seq2BandsVit-shaped
 * fallback. Defaults to --p7ibv's D&C deriver (p7_Seq2BandsIBV_dnc), the
 * same entry point --hmm --p7ibv itself calls, with --p7ibv-mode/-width's
 * own CLI defaults (cm->p7_ibv_mode/width are guaranteed to still hold
 * their cm.c defaults here: initialize_cm() reads --p7ibv-mode/-width/-delta
 * into the CM only with --p7ibv, which is incompatible with --p7kmerchain
 * (option table), and p7ibv_opt_errmsg() refuses them without --p7ibv
 * bands (brief 26_0821-225)).
 * ibv_delta/ibv_base_slab are passed in already resolved: ibv_base_slab to
 * the brief 26_0526-017 memory knee, exactly as the --hmm --p7ibv call sites resolve
 * it (the caller may not have `go`, e.g. the threaded worker). ibv_delta is
 * cm->p7_ibv_delta (struct default 3000), deliberately NOT --p7ibv-delta's
 * own CLI default (20000, what the direct --hmm --p7ibv call sites use) --
 * brief 26_0628-050 found 20000 provably worse than <=10000 on mir-2807 and
 * SNORA16 (a higher-forward-score but structurally wrong HMM registration
 * only becomes reachable at wide deltas); cm->p7_ibv_delta is never
 * CLI-overridden here: initialize_cm() reads --p7ibv-delta only with
 * --p7ibv, which is mutually exclusive with --p7kmerchain. Returns ncells=0
 * (not a hard failure) if
 * cm->fp7 is unusable, mirroring the derivers' own ncells==0 "fall back
 * further" convention -- caller should still fall through to the old
 * unbanded-OA Forward/Backward safety net in that vanishingly rare case. */
static int
kmer_gate_p7ibv_fallback(CM_t *cm, char *errbuf, const ESL_DSQ *dsq, int L, int do_trunc,
                          int ibv_delta, int ibv_base_slab,
                          int **ret_i2k, int **ret_kmin, int **ret_kmax, int *ret_ncells)
{
  *ret_i2k = NULL; *ret_kmin = NULL; *ret_kmax = NULL; *ret_ncells = 0;
  if (cm->fp7 == NULL) return eslOK;   /* caller falls back further */
  return p7_Seq2BandsIBV_dnc(cm, errbuf, dsq, L, ibv_delta, ibv_base_slab,
                              FALSE, /* do_boundary_widen: same as --hmm --p7ibv */
                              do_trunc, cm->p7_ibv_mode, cm->p7_ibv_width,
                              ret_i2k, ret_kmin, ret_kmax, ret_ncells);
}

/* brief 26_0821-141: --devdiag report of the HMM-only posterior decode's
 * counts (CM_P7_DECSTATS, cm_p7_band.c), shared by the serial and threaded
 * paths. On a correct band all are 0 and fb_incons is ~1e-8 nats; a dead
 * row, a non-finite cell or a large fb_incons means some posteriors were
 * zeroed or are wrong. */
static void
hmm_decstats_report(const ESL_SQ *sq, const CM_P7_DECSTATS *st)
{
  if (cm_StageVerbose())
    fprintf(stderr, "#HMMDECODE seq=%s L=%d rows=%ld dead_rows=%ld nonfinite=%ld fb_incons=%.3g drift_max=%.3g\n",
            sq->name, (int) sq->n, (long) st->nrow, (long) st->ndead, (long) st->nnonfinite, st->fb_incons, st->drift_max);
}

/* brief 26_0821-141: TRUE if the HMM-only posterior decode failed (see
 * CM_P7_DECSTATS). With a finite Forward total every band row is crossed by
 * some complete parse, so on correct double-precision F/B a dead row or a
 * non-finite cell cannot occur, and a row's max of F+B lies within
 * [-log(nstates), 0] of the Forward total to ~1e-7 nats (measured <= 4.4e-7
 * at genome scale). Any of these means the posteriors, and so the OA
 * alignment and its PP line, are wrong: fail rather than write them.
 * Call only after the no-parse (non-finite Forward total) case is handled. */
#define HMM_DECODE_FB_INCONS_MAX 1.0   /* nats */
static int
hmm_decode_failed(const CM_P7_DECSTATS *st)
{
  return (st->ndead > 0 || st->nnonfinite > 0 || st->fb_incons > HMM_DECODE_FB_INCONS_MAX);
}
#define HMM_DECODE_FAIL_FMT "HMM-only posterior decoding failed for sequence %s (%ld dead rows, %ld non-finite cells,\nForward/Backward inconsistent by %.3g nats): the alignment would be unreliable."

/* brief 26_0821-096: --hmm banded-OA no-parse fallback, shared by the serial
 * (hmm_alignment()) and threaded (hmm_pipeline_thread()) paths. Called when the
 * banded HMM Forward total came back non-finite: the p7 band contains no
 * complete parse of the sequence, so the posterior/OA traceback that follows is
 * meaningless (it used to be emitted anyway, exit 0, as a garbage alignment).
 *
 * The first time this happens for a sequence whose band did NOT come from IBV,
 * free the failed band, and re-derive it with the IBV
 * D&C deriver via kmer_gate_p7ibv_fallback() (same delta/base-slab settings as
 * kmerchain's no-anchor fallback; still truncation-aware if <do_trunc>), so the
 * caller can retry once. IBV D&C is used because it is memory-bounded at genome
 * scale; a full-matrix band builder (p7_Seq2BandsVit or unbanded p7 F/B) is
 * deliberately NOT a fallback here, and neither is non-truncated alignment.
 * If the band was already from IBV, or the retry also had no parse, fail.
 *
 * <band_src> names the deriver of the sequence's original band; <*ret_retried>
 * is FALSE on the first call for a sequence and set TRUE here on retry.
 *
 * Returns eslOK if the caller should retry with the new band, else an
 * error status with the message in <errbuf> (HMM_ERRBUFSIZE), so that
 * the MPI worker can report it too (brief 26_0821-192). */
#define HMM_ERRBUFSIZE 1024
static int
hmm_fail(char *errbuf, int status, const char *format, ...)
{
  va_list ap;
  va_start(ap, format);
  vsnprintf(errbuf, HMM_ERRBUFSIZE, format, ap);
  va_end(ap);
  return status;
}

static int
hmm_noparse_fallback(CM_t *cm, const ESL_SQ *sq, int do_trunc, int ibv_base_slab,
                     int band_is_ibv, const char *band_src, int *ret_retried,
                     int **ret_i2k, int **ret_kmin, int **ret_kmax, int *ret_ncells, char *errbuf)
{
  char derrbuf[eslERRBUFSIZE];
  int  status;

  if (*ret_retried)
    return hmm_fail(errbuf, eslFAIL, "no-parse p7 band for sequence %s: neither the %s band nor the --p7ibv-mem retry band\n"
                    "contains a complete parse (banded HMM Forward total not finite).",
                    sq->name, band_src);
  if (band_is_ibv)
    return hmm_fail(errbuf, eslFAIL, "no-parse p7 band from %s for sequence %s: no complete parse under this band\n"
                    "(banded HMM Forward total not finite), and IBV is the last-resort band deriver.",
                    band_src, sq->name);
  if (cm == NULL || cm->fp7 == NULL)
    return hmm_fail(errbuf, eslFAIL, "no-parse p7 band from %s for sequence %s: no complete parse under this band\n"
                    "(banded HMM Forward total not finite), and no filter p7 HMM for a --p7ibv-mem retry.",
                    band_src, sq->name);

  free(*ret_i2k);  *ret_i2k  = NULL;
  free(*ret_kmin); *ret_kmin = NULL;
  free(*ret_kmax); *ret_kmax = NULL;
  if ((status = kmer_gate_p7ibv_fallback(cm, derrbuf, sq->dsq, sq->n, do_trunc,
                                         cm->p7_ibv_delta, ibv_base_slab,
                                         ret_i2k, ret_kmin, ret_kmax, ret_ncells)) != eslOK)
    return hmm_fail(errbuf, status, "--p7ibv-mem no-parse retry failed for sequence %s: %s", sq->name, derrbuf);
  if (*ret_ncells == 0)
    return hmm_fail(errbuf, eslFAIL, "--p7ibv-mem no-parse retry produced no band for sequence %s", sq->name);
  *ret_retried  = TRUE;
  return eslOK;
}

/* hmm_unbanded_oa()
 * Unbanded optimal accuracy alignment of <dsq> (length <L>) to <gm>, for
 * --hmmnoband. Forward and Backward use double recursions into float matrices
 * <gxf> and <gxb> (grown here), the posteriors are decoded into <gxb>, and
 * the OA alignment is computed in a double matrix whose first rows reuse
 * <gxf>'s memory, dead once the posteriors exist. HMMER's float generic
 * p7_GForward()/p7_GBackward()/p7_GOptimalAccuracy() accumulate log-space
 * rounding error on long sequences, as they did in envelope definition
 * (briefs 26_0821-161, 26_0821-163). Peak DP memory is HMM_UNBANDED_OA_NMAT
 * float matrices: <gxf>, <gxb>, and the double rows that do not fit in
 * <gxf>. The OA trace goes in <tr>, the Forward score (nats) in
 * <*ret_fwdsc>. Returns eslOK, or an error status with the message in
 * <errbuf> (HMM_ERRBUFSIZE), so that an MPI worker can report it
 * (brief 26_0821-193).
 */
#define HMM_UNBANDED_OA_NMAT 3
static int
hmm_unbanded_oa(const ESL_SQ *sq, const P7_PROFILE *gm, P7_GMX *gxf, P7_GMX *gxb, P7_TRACE *tr, float *ret_fwdsc, char *errbuf)
{
  CM_P7_GMXD *oax = NULL;
  int         L   = sq->n;
  float       oasc;
  int         status;

  if (p7_gmx_GrowTo(gxf, gm->M, L) != eslOK || p7_gmx_GrowTo(gxb, gm->M, L) != eslOK)
    return hmm_fail(errbuf, eslEMEM, "out of memory in unbanded HMM alignment of sequence %s (M=%d, L=%d)", sq->name, gm->M, L);
  if ((status = cm_p7_GForwardDbl (sq->dsq, L, gm, gxf, ret_fwdsc)) != eslOK ||
      (status = cm_p7_GBackwardDbl(sq->dsq, L, gm, gxb, NULL))      != eslOK)
    return hmm_fail(errbuf, status, "out of memory in unbanded HMM Forward/Backward of sequence %s (M=%d, L=%d)", sq->name, gm->M, L);
  p7_GDecoding(gm, gxf, gxb, gxb);
  if ((oax = cm_p7_gmxd_CreateOver(gxf, gm->M, L)) == NULL)
    return hmm_fail(errbuf, eslEMEM, "out of memory in unbanded HMM optimal accuracy alignment of sequence %s (M=%d, L=%d)", sq->name, gm->M, L);
  cm_p7_GOptimalAccuracyDbl(gm, gxb, oax, &oasc);
  status = cm_p7_GOATraceDbl(gm, gxb, oax, tr);
  cm_p7_gmxd_Destroy(oax);
  if (status != eslOK)
    return hmm_fail(errbuf, status, "unbanded HMM optimal accuracy traceback failed for sequence %s", sq->name);
  return eslOK;
}

/* hmm_unbanded_oa_mb()
 * DP memory (Mb) of hmm_unbanded_oa() for an <M> x <L> problem: the
 * float matrices' cells and specials, plus the double OA matrix's
 * specials and row pointers.
 */
static double
hmm_unbanded_oa_mb(int M, int L)
{
  double cells = (double) sizeof(float)  * (double)(M + 1) * (double)(L + 1) * (double) p7G_NSCELLS * (double) HMM_UNBANDED_OA_NMAT;
  double xspec = (double) sizeof(float)  * (double)(L + 1) * (double) p7G_NXCELLS * 2.0
               + (double) sizeof(double) * (double)(L + 1) * (double) (p7G_NXCELLS + 1);
  return (cells + xspec) / (1024.0 * 1024.0);
}

static void serial_master(ESL_GETOPTS *go, struct cfg_s *cfg);
static int  serial_loop  (WORKER_INFO *info, char *errbuf, ESL_SQ_BLOCK *sq_block, ESL_RANDOMNESS *r);
static void hmm_master(ESL_GETOPTS *go, struct cfg_s *cfg, CM_t *cm, int ncpus, int nproc);
static void output_hmm_insert_info(FILE *ifp, ESL_SQ **sqarr, P7_TRACE **tr, int nseq, int M);

#ifdef HMMER_THREADS
static int  thread_loop(WORKER_INFO *info, char *errbuf, ESL_THREADS *obj, ESL_WORK_QUEUE *queue, ESL_SQ_BLOCK *sq_block);
static void pipeline_thread(void *arg);
static int  hmm_thread_loop(WORKER_INFO *info, ESL_THREADS *obj, ESL_WORK_QUEUE *queue, ESL_SQ **sqarr, int nseq);
static void hmm_pipeline_thread(void *arg);
#endif /*HMMER_THREADS*/

#if HAVE_MPI 
static int  mpi_master   (ESL_GETOPTS *go, struct cfg_s *cfg);
static int  mpi_worker   (ESL_GETOPTS *go, struct cfg_s *cfg);
static void mpi_failure  (char *format, ...);
/* the MPI master's state of its workers (see mpi_align_block()) */
typedef struct mpi_workers_s {
  int   nproc;       /* number of MPI processes, master included */
  int  *idle;        /* [0..nidle-1] workers free between blocks */
  int   nidle;
  int  *ready_seen;  /* [1..nproc-1] TRUE once that worker's ready message is received */
  char *buf;         /* the master's MPI buffer */
  int   nalloc;      /* its allocated size */
} MPI_WORKERS;
/* where hmm_mpi_recv_result() puts a block's HMM-only results */
typedef struct {
  P7_TRACE **trA;
  float     *stA;
} HMM_MPI_RESULTS;
static MPI_WORKERS *mpi_workers_Create(int nproc);
static void mpi_workers_Destroy(MPI_WORKERS *mw);
static void mpi_workers_Stop(MPI_WORKERS *mw);
static void mpi_align_block(MPI_WORKERS *mw, ESL_SQ_BLOCK *sq_block, void (*recv_result)(char *buf, int n, ESL_SQ_BLOCK *sq_block, int wi, void *arg), void *arg);
static void hmm_mpi_recv_result(char *buf, int n, ESL_SQ_BLOCK *sq_block, int wi, void *arg);
/* where cm_mpi_recv_result() puts a block's CM alignment results */
typedef struct {
  CM_ALNDATA  **merged_dataA;
  int           nmap_cur;
  ESL_ALPHABET *abc;
} CM_MPI_RESULTS;
static void cm_mpi_recv_result(char *buf, int n, ESL_SQ_BLOCK *sq_block, int wi, void *arg);
#define INFERNAL_ERROR_TAG          1
#define INFERNAL_DSQ_TAG            2
#define INFERNAL_INITIALREADY_TAG   3
#define INFERNAL_ALNDATA_TAG        4
#endif

/* Functions to avoid code duplication for common tasks */
static void process_commandline(int argc, char **argv, ESL_GETOPTS **ret_go, char **ret_cmfile, char **ret_sqfile, int *ret_infmt, int *ret_outfmt);
static int  output_header(FILE *ofp, const ESL_GETOPTS *go, char *cmfile, char *sqfile, CM_t *cm, int ncpus);
static int  init_master_cfg (const ESL_GETOPTS *go, struct cfg_s *cfg, char *errbuf);
static int  init_shared_cfg (const ESL_GETOPTS *go, struct cfg_s *cfg, char *errbuf);
static int  initialize_cm(const ESL_GETOPTS *go, struct cfg_s *cfg, char *errbuf, CM_t *cm);
static int  map_alignment(const char *msafile, CM_t *cm, int noss_used, char *errbuf, CM_ALNDATA ***ret_dataA, int *ret_ndata, char **ret_ss);
static int  output_alignment(ESL_GETOPTS *go, struct cfg_s *cfg, char *errbuf, CM_t *cm, FILE *ofp, CM_ALNDATA **dataA, int ndata, char *map_sscons);
static void output_info_file_header(FILE *fp, char *firstline, char *elstring);
static int  output_scores(FILE *ofp, CM_t *cm, char *errbuf, CM_ALNDATA **dataA, int ndata, int first_idx, int be_verbose);
/*static int  add_annotation_to_msa(ESL_GETOPTS *go, char *errbuf, ESL_MSA *msa);*/

/* Functions that enable memory efficiency by storing only a fraction
 * of the seqs/parsetrees from target file in memory at once.
 */
static int  create_and_output_final_msa(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, CM_t *cm, int nali, char *tmpfile, const char *ppcons);
static void update_maxins_and_maxel(ESL_MSA *msa, int clen, int64_t alen, int *maxins, int *maxel);
static int  determine_gap_columns_to_add(ESL_MSA *msa, int *maxins, int *maxel, int clen, int **ret_ngap_insA, int **ret_ngap_elA, int **ret_ngap_eitherA, char *errbuf);
static void inflate_gc_with_gaps_and_els(FILE *ofp, ESL_MSA *msa, int *ngap_insA, int *ngap_elA, char **ret_ss_cons2print, char **ret_rf2print);
static void configure_root_inserts(CM_t *cm, float to_insert_prob, float self_insert_prob);

int
main(int argc, char **argv)
{
  int              status   = eslOK;

  ESL_GETOPTS     *go  = NULL;    /* command line processing                 */
  struct cfg_s     cfg;           /* configuration data                      */

  /* start stopwatch */
  ESL_STOPWATCH   *w   = NULL;    /* for overall timing                      */
  if((w = esl_stopwatch_Create()) == NULL) cm_Fail("out of memory, trying to create stopwatch");
  esl_stopwatch_Start(w);

  /* Set processor specific flags */
  impl_Init();

  /* Initialize what we can in the config structure (without knowing the alphabet yet)
   */
  cfg.cmfile      = NULL;
  cfg.sqfile      = NULL;
  cfg.cmfp        = NULL; 
  cfg.sqfp        = NULL; 
  cfg.do_mpi      = FALSE;               /* this gets reset below, if we init MPI */
  cfg.nproc       = 0;                   /* this gets reset below, if we init MPI */
  cfg.my_rank     = 0;                   /* this gets reset below, if we init MPI */
  cfg.abc         = NULL; 

  cfg.tmpfp       = NULL;	         /* opened in init_master_cfg() in masters, stays NULL for workers */
  cfg.ofp         = NULL;	         /* opened in init_master_cfg() in masters, stays NULL for workers */
  cfg.tfp         = NULL;	         /* opened in init_master_cfg() in masters, stays NULL for workers */
  cfg.ifp         = NULL;	         /* opened in init_master_cfg() in masters, stays NULL for workers */
  cfg.efp         = NULL;	         /* opened in init_master_cfg() in masters, stays NULL for workers */
  cfg.sfp         = NULL;	         /* opened in init_master_cfg() in masters, stays NULL for workers */
  cfg.rfp         = NULL;	         /* opened in init_master_cfg() in masters, stays NULL for workers */
  cfg.bpcons_acc  = NULL;                /* created on first merge block under --bpcons/--bpcov, NULL otherwise */


  cfg.infmt       = eslSQFILE_UNKNOWN;    /* reset below in process_commandline() */
  cfg.outfmt      = eslMSAFILE_STOCKHOLM; /* reset below in process_commandline() */
  cfg.do_oneblock = FALSE;                /* reset below after process_commandline() call */

  /* Initializations */
  init_ilogsum();
  FLogsumInit();
  /* HMMER's p7_FLogsum() uses its OWN static lookup table, distinct from
   * Infernal's FLogsum()/ILogsum() tables initialized just above. Without this
   * call that table stays all-zero, and p7_FLogsum(a,b) silently degenerates
   * into max(a,b) -- turning any Forward recursion that uses it into Viterbi.
   * cmsearch.c and cmscan.c already call it; cmalign did not. Latent today
   * (every p7_FLogsum() caller is currently unreachable from cmalign), so this
   * is prophylactic and byte-neutral -- but it becomes live the moment any of
   * those kernels is put back on a cmalign path. p7_FLogsumInit() is
   * idempotent and deterministic, and this is the main thread before any
   * worker exists, which is the placement cm_p7_modelmaker.c:826-833 requires.
   */
  p7_FLogsumInit();
  process_commandline(argc, argv, &go, &(cfg.cmfile), &(cfg.sqfile), &(cfg.infmt), &(cfg.outfmt));

  /* Determine if we need to output the alignment all at once in a
   * single block. If not, and we can tell the alignment is going to
   * be big, we'll output temporary alignments of one block of
   * sequences at a time in Pfam format then go back and merge them
   * all at the end. This saves memory by only requiring we keep 1
   * block in memory at a time.
   */
  if((cfg.outfmt != eslMSAFILE_STOCKHOLM && cfg.outfmt != eslMSAFILE_PFAM) || 
     (esl_opt_GetBoolean(go, "--ileaved"))) { 
    /* format is not Stockholm, nor Pfam OR --ileaved enabled for interleaved alignment */
    cfg.do_oneblock = TRUE;
  }
  else { 
    cfg.do_oneblock = FALSE;
  }

  /* update cfg now that we have go */
  cfg.abc_out    = esl_opt_GetBoolean(go, "--dnaout") ? esl_alphabet_Create(eslDNA) : esl_alphabet_Create(eslRNA);

  /* Figure out who we are, and send control there: 
   * we might be an MPI master, an MPI worker, or a serial program.
   */
#ifdef HAVE_MPI

#if eslDEBUGLEVEL >= 1
  pid_t pid;
  /* get the process id */
  pid = getpid();
  printf("#DEBUG: The process id is %d\n", pid);
  fflush(stdout);
#endif

  /* pause the execution of the programs execution until the user has a
   * chance to attach with a debugger and send a signal to resume execution
   * i.e. (gdb) signal SIGCONT
   */
  if (esl_opt_GetBoolean(go, "--stall")) pause();

  if (esl_opt_GetBoolean(go, "--mpi")) 
    {
      cfg.do_mpi     = TRUE;
      MPI_Init(&argc, &argv);
      MPI_Comm_rank(MPI_COMM_WORLD, &(cfg.my_rank));
      MPI_Comm_size(MPI_COMM_WORLD, &(cfg.nproc));

      if(cfg.nproc == 1) cm_Fail("MPI mode, but only 1 processor running... (did you execute mpirun?)");

      if (cfg.my_rank > 0)  status = mpi_worker(go, &cfg);
      else 		    status = mpi_master(go, &cfg);

      MPI_Finalize();
    }
  else
#endif /*HAVE_MPI*/
    {
      serial_master(go, &cfg);
    }
  esl_stopwatch_Stop(w);

  /* Close output files */
  if(cfg.ofp   != NULL && esl_opt_IsUsed(go, "-o")) { 
    fclose(cfg.ofp); 
    /* print timing to stdout, only if aln was not output to stdout */
    printf("#\n");
    esl_stopwatch_Display(stdout, w, "# CPU time: ");
  }
  if(cfg.tmpfp != NULL) fclose(cfg.tmpfp);
  if(cfg.bpcons_acc != NULL) cm_alignment_bpcons_acc_Destroy(cfg.bpcons_acc); /* normally freed in create_and_output_final_msa; safety net */
  if(cfg.tfp   != NULL) fclose(cfg.tfp);
  if(cfg.ifp   != NULL) fclose(cfg.ifp); 
  if(cfg.efp   != NULL) fclose(cfg.efp); 
  if(cfg.sfp   != NULL) fclose(cfg.sfp); 
  if(cfg.cmfp  != NULL) cm_file_Close(cfg.cmfp);
  if(cfg.sqfp  != NULL) esl_sqfile_Close(cfg.sqfp);

  if(cfg.abc     != NULL) esl_alphabet_Destroy(cfg.abc);
  if(cfg.abc_out != NULL) esl_alphabet_Destroy(cfg.abc_out);
  esl_stopwatch_Destroy(w);
  esl_getopts_Destroy(go);

  return status;
}

/* autoswitch_force_opt()
 *
 * Force option <optname> in <go> into the exact internal state that
 * esl_opt_ProcessCmdline() would produce had the user typed it on the
 * command line (setby = SETBY_CMDLINE). For booleans, pass <strval> =
 * NULL; for valued options, <strval> must be a string with program
 * lifetime (a string literal), because the cmdline path stores the
 * pointer without allocating (valloc stays 0). Mirrors easel's internal
 * set_option() do_alloc=FALSE path, including its last step: each option
 * toggle-tied to <optname> that is on is turned off, as if by the command
 * line (so forcing --p7band turns --hbanded off, as typing it does).
 * Getopts' requirement and incompatibility checks have already run when
 * this is called, so callers must only force combinations those checks
 * would accept. Used only by maybe_hmm_autoswitch() and the functions
 * it calls, and maybe_kmerchain_default().
 */
static void
autoswitch_force_opt(ESL_GETOPTS *go, char *optname, char *strval)
{
  int   opti = -1, togi, i;
  char *s;
  int   n;

  for (i = 0; i < go->nopts; i++)
    if (strcmp(optname, go->opt[i].name) == 0) { opti = i; break; }
  if (opti == -1) cm_Fail("autoswitch_force_opt(): no such option %s", optname);

  if (go->valloc[opti] > 0) { free(go->val[opti]); go->valloc[opti] = 0; }
  go->setby[opti] = eslARG_SETBY_CMDLINE;
  if (go->opt[opti].type == eslARG_NONE)
    go->val[opti] = go->opt[opti].defval ? go->opt[opti].defval : (char *) TRUE;
  else
    go->val[opti] = strval;

  /* unset all options toggle-tied to this one (a comma-separated list) */
  for (s = go->opt[opti].toggle_opts; s != NULL && *s != '\0'; s += (s[n] == ',') ? n+1 : n) {
    n = strcspn(s, ",");
    for (togi = 0; togi < go->nopts; togi++)
      if (strlen(go->opt[togi].name) == (size_t) n && strncmp(s, go->opt[togi].name, n) == 0) break;
    if (togi == go->nopts) cm_Fail("autoswitch_force_opt(): bad toggle list for %s", optname);
    if (togi == opti || go->val[togi] == NULL) continue;
    go->setby[togi] = eslARG_SETBY_CMDLINE;
    if (go->valloc[togi] > 0) { free(go->val[togi]); go->valloc[togi] = 0; }
    go->val[togi] = NULL;
  }
}

/* maybe_hmm_autoswitch()
 *
 * cmsearch auto-switches to HMM-only mode on 0-basepair CMs
 * (cm_pipeline.c: do_hmmonly_cur = (... || cm_nbp == 0), where
 * cm_nbp = CMCountNodetype(cm, MATP_nd)). cmalign historically had no
 * analogous default: VADR-viral CMs are bps=0 (MATL-only) and VADR runs
 * cmalign WITHOUT --hmm, so they ground through full CM-DP even though a
 * bps=0 CM is a degenerate HMM (no MATP, no bifurcations) whose CM-DP and
 * HMM-DP score the same parsetree -- making the switch correctness-
 * preserving, not an approximation.
 *
 * If the loaded CM has 0 basepairs and the user gave neither --hmm nor
 * --nohmm, force HMM-only mode (--hmm) by setting it in <go> as if
 * given on the command line. As for an explicit --hmm, the band builder
 * is --p7ibv at CLEN <= CM_KMERCHAIN_DEFAULT_MINM (hmm_ibv_default()),
 * with --p7ibv-delta's own default margin (20000 milli-bits). Above it,
 * maybe_kmerchain_default() picks --p7kmerchain, as for every other
 * HMM-only run (brief 26_0821-155). A builder of the user's own
 * (--p7ibv, --p7kmerchain) requires --hmm, which returns early below, or
 * --p7band, which the caller then rejects as needing CM alignment.
 *
 * History: brief 26_0526-013's follow-up (2026-08-07) forced a tight
 * --p7ibv-delta 1000 above CLEN 4000 (CM_AUTOSWITCH_TIGHT_DELTA_MINM). That
 * 1-bit margin only worked because the float IBV through-scores drifted by
 * hundreds of bits at genome scale, which inflated the band 25-3000x.
 * With the drift fixed (row-max threshold and double-precision F/B, brief
 * 26_0821-144), the 1-bit band is ~1 cell per row: on 36 rows of 7.6-197
 * kb it lost a median 115 bits of HMM score against 20000 (up to 5,711 on
 * a hard EBV genome, whose fr10 fell from 0.978 to 0.836). No margin below
 * 20000 came within 1 bit of it on every row (10000: 34 of 36 rows off,
 * median 25 bits), and 20000 had the best alignments. The band calculation,
 * which dominates the run time, does not depend on the margin; the wider
 * band costs seconds. So the size-conditional override was removed. Then
 * brief 26_0821-155 made kmerchain the builder above CLEN 4000 (about as
 * accurate as IBV there, and ~360x faster on genomes; briefs
 * 26_0821-144/26_0821-152). bps>0 CMs are never touched here, and --nohmm
 * still forces CM DP.
 */
/* TRUE once maybe_hmm_autoswitch() has switched to HMM mode. The switch
 * sets options as if given on the command line, so esl_opt_IsUsed()
 * can't tell it from a user's --hmm; output_header() reads this to say
 * the mode was auto-selected (brief 26_0821-135). */
static int hmm_autoswitched = FALSE;
static const char *hmm_kept_cm_opt = NULL; /* the option that kept a 0-basepair CM on CM alignment, for output_header() */
static int hmm_mapped_cyk = FALSE;         /* TRUE if --cyk was taken as --hmmvit, for output_header() */
static int hmm_mapped_nonbanded = FALSE;   /* TRUE if --nonbanded was taken as --hmmnoband, for output_header() */
static const char *hmm_cm_only_option(const ESL_GETOPTS *go);

/* hmm_cm_method_option()
 * Incept: EPN, Tue Nov 10 2026 (w/Claude)
 *
 * The first option set in <go> that selects a CM alignment method with
 * no HMM-only counterpart, or NULL: --sample, --small, --ckpt, --p7band,
 * or a typed --hbanded (it is on by default, so only if typed). One of
 * these keeps a 0-basepair CM on CM alignment, as if --nohmm were given,
 * and output_header() says so (brief 26_0821-192).
 */
static const char *
hmm_cm_method_option(const ESL_GETOPTS *go)
{
  int i;

  for (i = 0; hmm_cm_opts[i].name != NULL; i++) {
    if (hmm_cm_opts[i].kind != HMMOPT_CM_METHOD) continue;
    if (strcmp(hmm_cm_opts[i].name, "--hbanded") == 0) {
      if (esl_opt_GetSetter(go, "--hbanded") != eslARG_SETBY_DEFAULT && esl_opt_GetBoolean(go, "--hbanded")) return hmm_cm_opts[i].name;
    }
    else if (esl_opt_IsOn(go, hmm_cm_opts[i].name)) return hmm_cm_opts[i].name;
  }
  return NULL;
}

/* autoswitch_unset_opt()
 * Incept: EPN, Tue Nov 10 2026 (w/Claude)
 *
 * Turn boolean option <optname> off in <go>, as if never given, after
 * getopts' checks have run (counterpart of autoswitch_force_opt()).
 */
static void
autoswitch_unset_opt(ESL_GETOPTS *go, char *optname)
{
  int i;
  for (i = 0; i < go->nopts; i++)
    if (strcmp(optname, go->opt[i].name) == 0) {
      if (go->valloc[i] > 0) { free(go->val[i]); go->valloc[i] = 0; }
      go->val[i]   = NULL;
      go->setby[i] = eslARG_SETBY_DEFAULT;
      return;
    }
  cm_Fail("autoswitch_unset_opt(): no such option %s", optname);
}

/* hmm_map_method_options()
 * Incept: EPN, Tue Nov 10 2026 (w/Claude)
 *
 * In HMM-only mode (--hmm, explicit or auto-switched), take the two CM
 * method options that have an HMM-only counterpart as that counterpart:
 * --cyk (the most likely alignment) as --hmmvit (the HMM's Viterbi
 * alignment), and --nonbanded as --hmmnoband (unbanded optimal accuracy
 * alignment). The CM options are then turned off, so initialize_cm()
 * configures no CM DP for them. process_commandline() has rejected the
 * combinations with a band builder or the other HMM sub-mode (brief
 * 26_0821-192).
 */
static void
hmm_map_method_options(ESL_GETOPTS *go)
{
  if (esl_opt_GetBoolean(go, "--cyk")) {
    if (! esl_opt_GetBoolean(go, "--hmmvit")) autoswitch_force_opt(go, "--hmmvit", NULL);
    autoswitch_unset_opt(go, "--cyk");
    hmm_mapped_cyk = TRUE;
    if (esl_opt_GetBoolean(go, "--nonbanded")) autoswitch_unset_opt(go, "--nonbanded"); /* Viterbi uses no bands */
  }
  else if (esl_opt_GetBoolean(go, "--nonbanded")) {
    if (! esl_opt_GetBoolean(go, "--hmmvit") && ! esl_opt_GetBoolean(go, "--hmmnoband")) autoswitch_force_opt(go, "--hmmnoband", NULL);
    autoswitch_unset_opt(go, "--nonbanded");
    hmm_mapped_nonbanded = TRUE;
  }
}
/* The error for an option that needs CM alignment on a CM that the
 * switch aligns with its HMM: option name, CM name. */
#define HMM_AUTOSWITCH_OPT_FMT "%s requires CM alignment, but %s has no base pairs and is aligned with its HMM by default; add --nohmm to use the CM."
/* hmm_ibv_default()
 * Incept: EPN, Tue Nov 17 2026 (w/Claude)
 *
 * In HMM-only mode (--hmm, explicit or auto-switched) at CLEN <=
 * CM_KMERCHAIN_DEFAULT_MINM, with no band choice of the user's
 * (--p7ibv, --p7kmerchain, --hmmvit, --hmmnoband): force --p7ibv, the
 * Forward/Backward-derived bands, at --p7ibv-delta's default margin.
 * Above it, maybe_kmerchain_default() picks --p7kmerchain. Call after
 * hmm_map_method_options(), which may set --hmmvit or --hmmnoband.
 *
 * Before (brief 26_0821-200), explicit --hmm used bands of +/-30 model
 * positions around the HMM's Viterbi trace, while a 0-basepair CM
 * switched to HMM-only alignment got these IBV bands. On 723 rmark4h
 * families (4,004 sequences), the Viterbi-trace bands were more than
 * 0.05 worse than unbanded optimal accuracy (--hmmnoband) on 34
 * sequences, 17 of them anchored on the wrong part of the model; IBV
 * bands on 1. IBV cost up to ~3.6x the CPU of the Viterbi-trace bands
 * on the largest models (about 1 s per family) and less memory (brief
 * 26_0821-198). The Viterbi-trace band is no longer a user choice for
 * HMM-only alignment; it remains only as kmerchain's last fallback
 * (see hmm_align_one()).
 */
static void
hmm_ibv_default(ESL_GETOPTS *go, const CM_t *cm)
{
  if (cm->clen > CM_KMERCHAIN_DEFAULT_MINM) return;
  if (esl_opt_GetBoolean(go, "--p7ibv")  || esl_opt_GetBoolean(go, "--p7kmerchain") ||
      esl_opt_GetBoolean(go, "--hmmvit") || esl_opt_GetBoolean(go, "--hmmnoband")) return;
  autoswitch_force_opt(go, "--p7ibv", NULL);
}

static void
maybe_hmm_autoswitch(ESL_GETOPTS *go, CM_t *cm)
{
  if (esl_opt_GetBoolean(go, "--hmm"))    { hmm_map_method_options(go); hmm_ibv_default(go, cm); return; } /* user requested HMM mode */
  if (CMCountNodetype(cm, MATP_nd) != 0)  return; /* structured CM: leave untouched           */
  if (esl_opt_GetBoolean(go, "--nohmm"))  return; /* explicit override: force CM-DP            */
  /* Brief 26_0821-192: a CM method with no HMM-only counterpart (--sample,
   * --small, --ckpt, --p7band, a typed --hbanded) keeps the CM, as --nohmm
   * does, and output_header() says why. --cyk and --nonbanded used to keep
   * the CM too (--nonbanded was silently overridden); they now switch, and
   * are taken as --hmmvit and --hmmnoband. CM-only output and tuning
   * options don't change the method: the caller makes them errors that
   * say to add --nohmm (hmm_cm_only_option()). */
  if ((hmm_kept_cm_opt = hmm_cm_method_option(go)) != NULL) return;

  autoswitch_force_opt(go, "--hmm", NULL);
  hmm_map_method_options(go);
  hmm_ibv_default(go, cm);
  hmm_autoswitched = TRUE;
}

/* maybe_kmerchain_default()
 *
 * Above CM_KMERCHAIN_DEFAULT_MINM consensus columns (CLEN > 4000),
 * kmerchain (k-mer seed-and-chain p7 bands, --p7kmerchain) is the default
 * band builder (brief 26_0821-155). Must be called after
 * maybe_hmm_autoswitch(). Forces options in <go> as if given on the
 * command line:
 *
 *   HMM-only mode (--hmm, explicit or auto-switched) with no band choice
 *   of the user's (--p7ibv, --p7kmerchain, --hmmvit, --hmmnoband): add
 *   --p7kmerchain. Before, explicit --hmm used p7 Viterbi-trace bands and
 *   the 0-bp auto-switch used --p7ibv. Opt out with --hmm --p7ibv.
 *
 *   CM mode (any bp CM; a 0-bp CM with --nohmm), when the user chose no
 *   band, engine or algorithm mode: add --p7band --p7kmerchain, i.e. CM DP
 *   in kmerchain bands instead of CP9 HMM bands. Opt out with --hbanded.
 *   The modes left alone, and why:
 *     --hbanded (explicit) the opt-out; detected by its setter, as it is on by default
 *     --nonbanded          no bands at all
 *     --p7band             keeps its own builder (Viterbi trace unless told)
 *     --small              d&c CYK; requires --nonbanded anyway
 *     --cyk, --sample      algorithm choices whose band source was not
 *                          measured with kmerchain: keep CP9 bands
 *     --ckpt               developer engine choice (checkpointed CP9-banded OA)
 *   Modifiers such as -g, --notrunc, --tau, --fixedtau and --mxsize don't
 *   suppress it: brief 26_0821-137 measured kmerchain under VADR's line
 *   (-g --tau 0.001 --fixedtau --mxsize 4000 ...).
 *
 * The forced combinations pass every option check in
 * process_commandline(): --p7kmerchain requires --p7band or --hmm and is
 * incompatible with --p7ibv, --hmmvit and --hmmnoband, all of which are
 * excluded above.
 */
/* TRUE once maybe_kmerchain_default() has chosen kmerchain; output_header()
 * reads it to say the band builder was auto-selected. */
static int kmerchain_autoselected = FALSE;
static void
maybe_kmerchain_default(ESL_GETOPTS *go, CM_t *cm)
{
  if (cm->clen <= CM_KMERCHAIN_DEFAULT_MINM) return;

  if (esl_opt_GetBoolean(go, "--hmm")) {
    if (esl_opt_GetBoolean(go, "--p7ibv")  || esl_opt_GetBoolean(go, "--p7kmerchain") ||
        esl_opt_GetBoolean(go, "--hmmvit") || esl_opt_GetBoolean(go, "--hmmnoband")) return;
    autoswitch_force_opt(go, "--p7kmerchain", NULL);
  }
  else {
    /* --hbanded is on by default and its default value is the string
     * "default: CLEN<1000" (shown by -h), which is also what typing it
     * stores, so esl_opt_IsUsed() and esl_opt_IsDefault() can't tell typed
     * from default; the setter can. */
    if ((esl_opt_GetSetter(go, "--hbanded") != eslARG_SETBY_DEFAULT && esl_opt_GetBoolean(go, "--hbanded")) ||
        esl_opt_GetBoolean(go, "--nonbanded") ||
        esl_opt_GetBoolean(go, "--p7band")  || esl_opt_GetBoolean(go, "--small")     ||
        esl_opt_GetBoolean(go, "--cyk")     || esl_opt_GetBoolean(go, "--sample")    ||
        esl_opt_GetBoolean(go, "--ckpt")) return;
    autoswitch_force_opt(go, "--p7band", NULL); /* turns --hbanded off */
    autoswitch_force_opt(go, "--p7kmerchain", NULL);
  }
  kmerchain_autoselected = TRUE;
}

/* maybe_cp9env_default()
 * Incept: EPN, Thu Nov 26 2026 (w/Claude)
 *
 * For structured CMs (at least one base pair) with CM_CP9ENV_DEFAULT_MINM
 * <= CLEN <= CM_KMERCHAIN_DEFAULT_MINM (1000-4000 consensus columns), the
 * default band builder is the CP9 envelope (--p7band --p7cp9env): a
 * max-sum Forward/Backward over the CP9 HMM restricts its banded
 * Forward/Backward to the cells within 20 bits of the best parse at each
 * residue, and the CM bands come from that (brief 26_0821-219; designed
 * and measured in briefs 26_0821-206/26_0821-211/26_0821-215). Must be
 * called after maybe_hmm_autoswitch(). Forces the options as if given on
 * the command line, in CM mode only, when the user chose no band, engine
 * or algorithm mode: the same list maybe_kmerchain_default() leaves alone,
 * so --hbanded (typed) is the opt-out. 0-basepair CMs (HMM alignment, or
 * --nohmm) keep CP9 HMM bands. --notrunc uses the envelope too (brief
 * 26_0821-246): on full-length rRNA test sequences it gave the CP9
 * bands' alignments, 1.6-3.1x faster. --notrunc asserts full-length
 * input; on fragments (or sequences with flank, which cmalign inputs
 * should not have) either band method gives poor alignments, the
 * envelope sometimes worse.
 */
/* TRUE once maybe_cp9env_default() has chosen the CP9 envelope; output_header() reads it */
static int cp9env_autoselected = FALSE;
static void
maybe_cp9env_default(ESL_GETOPTS *go, CM_t *cm)
{
  if (cm->clen < CM_CP9ENV_DEFAULT_MINM || cm->clen > CM_KMERCHAIN_DEFAULT_MINM) return;
  if (CMCountNodetype(cm, MATP_nd) == 0) return;
  if (esl_opt_GetBoolean(go, "--hmm")) return;
  /* as in maybe_kmerchain_default(): the setter tells a typed --hbanded from its default */
  if ((esl_opt_GetSetter(go, "--hbanded") != eslARG_SETBY_DEFAULT && esl_opt_GetBoolean(go, "--hbanded")) ||
      esl_opt_GetBoolean(go, "--nonbanded") ||
      esl_opt_GetBoolean(go, "--p7band")  || esl_opt_GetBoolean(go, "--small")     ||
      esl_opt_GetBoolean(go, "--cyk")     || esl_opt_GetBoolean(go, "--sample")    ||
      esl_opt_GetBoolean(go, "--ckpt")) return;
  autoswitch_force_opt(go, "--p7band", NULL); /* turns --hbanded off */
  autoswitch_force_opt(go, "--p7cp9env", NULL);
  cp9env_autoselected = TRUE;
}

/* use_glocal_config()
 *
 * Returns TRUE if -g should configure the model for global alignment.
 * That is every -g run except truncation-aware HMM-only alignment
 * (--hmm, explicit or auto-switched, without --notrunc). There, every
 * alignment uses the Tgm profile, whose local entry is the truncation
 * entry, and an HMM has no EL states, so -g has nothing to act on (see
 * hmm_alignment()). Ignoring -g here makes it a byte-identical no-op in
 * that mode: initialize_cm() then configures the CM, and so builds
 * cm->mlp7 from the CP9, exactly as without -g, and output_header()
 * prints no "global" line. CM-mode and --notrunc runs are unchanged.
 * Must be called after maybe_hmm_autoswitch().
 */
static int
use_glocal_config(const ESL_GETOPTS *go)
{
  if (! esl_opt_GetBoolean(go, "-g")) return FALSE;
  if (esl_opt_GetBoolean(go, "--hmm") && ! esl_opt_GetBoolean(go, "--notrunc")) return FALSE;
  return TRUE;
}

/* serial_master()
 * The serial version of cmalign.
 * 
 * A master can only return if it's successful. All errors are handled immediately and fatally with cm_Fail().
 */
/* p7padplus_errmsg()
 * Incept: EPN, Wed Nov 11 2026 (w/Claude)
 *
 * The error message if --p7padplus was given where it has no effect,
 * else NULL. Call after maybe_hmm_autoswitch() and
 * maybe_kmerchain_default(), which may set --hmm, --p7band, --p7ibv or
 * --p7kmerchain. --p7padplus pads p7 bands from a trace or from k-mer
 * chain pins: CM alignment with --p7band, and HMM-only alignment's
 * --p7kmerchain bands. --p7ibv bands are not padded (they are set by
 * --p7ibv-delta), and --hmmvit and --hmmnoband use no bands (brief
 * 26_0821-193). Before, this was checked before the CM was read, so
 * --p7padplus was refused on a 0-basepair CM switched to HMM-only
 * alignment, and on a CM that kmerchain bands were chosen for by
 * default, and was accepted, and ignored, with --hmm --p7ibv. Until
 * brief 26_0821-200, --hmm --p7padplus also padded the Viterbi-trace
 * bands that were --hmm's default at CLEN <= 4000; --hmm uses --p7ibv
 * bands there now, so it is refused. A typed --p7padplus is refused
 * even if its value is the default.
 */
static const char *
p7padplus_errmsg(const ESL_GETOPTS *go)
{
  static char msg[256];
  const char *opt = NULL;

  /* the setter, not esl_opt_IsUsed(): a typed value equal to the
   * default (10) counts as not given by IsUsed(), and would be accepted
   * and ignored (brief 26_0821-225) */
  if (esl_opt_GetSetter(go, "--p7padplus") == eslARG_SETBY_DEFAULT || esl_opt_GetBoolean(go, "--p7band")) return NULL;
  if (! esl_opt_GetBoolean(go, "--hmm")) return "--p7padplus requires --p7band or --hmm";
  if      (esl_opt_GetBoolean(go, "--hmmvit"))    opt = hmm_mapped_cyk       ? "--cyk"       : "--hmmvit";
  else if (esl_opt_GetBoolean(go, "--hmmnoband")) opt = hmm_mapped_nonbanded ? "--nonbanded" : "--hmmnoband";
  if (opt != NULL) {
    snprintf(msg, sizeof(msg), "--p7padplus has no effect on HMM-only alignment with %s, which uses no bands; remove --p7padplus.", opt);
    return msg;
  }
  if (esl_opt_GetBoolean(go, "--p7ibv"))
    return "--p7padplus has no effect on --p7ibv bands, which are not padded (HMM-only alignment's default for a model of up to 4000 columns); remove --p7padplus, or use --hmm --p7kmerchain.";
  return NULL;
}

/* p7ibv_opt_errmsg()
 * Incept: EPN, Fri Dec 11 2026 (w/Claude)
 *
 * The error message if an --p7ibv tuning option (--p7ibv-delta,
 * --p7ibv-mode, --p7ibv-width, --p7ibv-mem, --p7ibv-base-slab) was given
 * but the bands are not --p7ibv bands, else NULL. --p7ibv-base-slab
 * tunes the divide-and-conquer deriver, which --hmm always uses and CM
 * alignment uses only with --p7ibv-mem, so with --p7ibv it is refused in
 * CM alignment without --p7ibv-mem. Call after maybe_hmm_autoswitch(),
 * maybe_kmerchain_default() and maybe_cp9env_default(), which may set
 * --hmm, --p7ibv or --p7kmerchain. The options used to require a typed
 * --p7ibv (option table reqs); since --hmm, typed or auto-switched, uses
 * --p7ibv bands by default for a model of up to 4000 consensus columns
 * (hmm_ibv_default()), they are accepted there too, and refused where
 * another band is in use: CM alignment without --p7ibv, k-mer chain bands
 * (above 4000 columns by default, or --p7kmerchain), and --hmmvit and
 * --hmmnoband, which use no bands (brief 26_0821-225). As for
 * --p7padplus, a typed value equal to the default counts as given.
 */
static const char *
p7ibv_opt_errmsg(const ESL_GETOPTS *go, const CM_t *cm)
{
  static char  msg[512];
  char        *ibvopts[] = { "--p7ibv-delta", "--p7ibv-mode", "--p7ibv-width", "--p7ibv-mem", "--p7ibv-base-slab" };
  const char  *opt  = NULL;
  const char  *mopt = NULL;
  int          i;

  if (esl_opt_GetBoolean(go, "--p7ibv")) {
    if (esl_opt_GetSetter(go, "--p7ibv-base-slab") != eslARG_SETBY_DEFAULT &&
        ! esl_opt_GetBoolean(go, "--hmm") && ! esl_opt_GetBoolean(go, "--p7ibv-mem"))
      return "--p7ibv-base-slab applies only to the divide-and-conquer --p7ibv deriver, which CM alignment uses only with --p7ibv-mem; add --p7ibv-mem, or remove --p7ibv-base-slab.";
    return NULL;
  }
  for (i = 0; i < 5 && opt == NULL; i++)
    if (esl_opt_GetSetter(go, ibvopts[i]) != eslARG_SETBY_DEFAULT) opt = ibvopts[i];
  if (opt == NULL) return NULL;

  if (esl_opt_GetBoolean(go, "--hmm")) {
    if      (esl_opt_GetBoolean(go, "--hmmvit"))    mopt = hmm_mapped_cyk       ? "--cyk"       : "--hmmvit";
    else if (esl_opt_GetBoolean(go, "--hmmnoband")) mopt = hmm_mapped_nonbanded ? "--nonbanded" : "--hmmnoband";
    if (mopt != NULL) {
      snprintf(msg, sizeof(msg), "%s has no effect on HMM-only alignment with %s, which uses no bands; remove %s.", opt, mopt, opt);
      return msg;
    }
  }
  if (esl_opt_GetBoolean(go, "--p7kmerchain")) {
    if (kmerchain_autoselected)
      snprintf(msg, sizeof(msg), "%s applies only to --p7ibv bands, but %s has %d consensus columns, and above %d cmalign uses --p7kmerchain bands by default; add --p7ibv (with --hmm or --p7band) to use --p7ibv bands, or remove %s.",
               opt, cm->name, cm->clen, CM_KMERCHAIN_DEFAULT_MINM, opt);
    else
      snprintf(msg, sizeof(msg), "%s has no effect on --p7kmerchain bands; remove %s, or use --p7ibv instead of --p7kmerchain.", opt, opt);
    return msg;
  }
  snprintf(msg, sizeof(msg), "%s applies only to --p7ibv bands (--p7band --p7ibv, or --hmm on a model of up to %d consensus columns); remove %s.",
           opt, CM_KMERCHAIN_DEFAULT_MINM, opt);
  return msg;
}

/* read_sq_block()
 * Incept: EPN, Mon Dec 28 2026 (w/Claude)
 *
 * Read the next block of complete sequences from <sqfp> into
 * <sq_block>; return esl_sqfile_ReadBlock()'s status. Fail if any
 * sequence in the block contains the nonresidue '*', which is not a
 * valid RNA or DNA character (cm_sq_CheckNonresidue(); brief
 * 26_0821-248), or has no residues (a sequence of only gap or
 * missing-data symbols counts as having none, esl_dsq_GetRawLen()):
 * cmalign can't align one, and some band derivers would throw in
 * p7_GTrace(). Every master reads every block
 * through here, and a block is read before the previous one is
 * aligned, so the run fails before anything in that block or the
 * previous one is aligned. MPI workers only see sequences the master
 * sent, so they need no check. <in_mpi> is TRUE in an MPI master,
 * which must fail through mpi_failure() to stop the workers
 * (brief 26_0821-245).
 */
static int
read_sq_block(ESL_SQFILE *sqfp, ESL_SQ_BLOCK *sq_block, int in_mpi)
{
  int   status;
  int   i;
  char *nrmsg = NULL;   /* cm_sq_CheckNonresidue()'s message */

  status = esl_sqfile_ReadBlock(sqfp, sq_block, -1, -1, /*max_init_window=*/FALSE, FALSE); /* FALSE says: read complete sequences */
  if (status != eslOK) return status;

  for (i = 0; i < sq_block->count; i++) {
    if (cm_sq_CheckNonresidue(sq_block->list + i, &nrmsg) != eslOK) {
#ifdef HAVE_MPI
      if (in_mpi) mpi_failure("%s", nrmsg);
#endif
      cm_Fail("%s", nrmsg);
    }
    if (esl_dsq_GetRawLen(sq_block->list[i].abc, sq_block->list[i].dsq) == 0) {
#ifdef HAVE_MPI
      if (in_mpi) mpi_failure("sequence %s has no residues; cmalign cannot align an empty sequence", sq_block->list[i].name);
#endif
      cm_Fail("sequence %s has no residues; cmalign cannot align an empty sequence", sq_block->list[i].name);
    }
  }
  return status;
}

/* oneblock_errmsg()
 * Incept: EPN, Wed Nov 11 2026 (w/Claude)
 *
 * The error message for a sequence file that is more than one block
 * (CMALIGN_MAX_NSEQ sequences or about eslSQFILE_BLOCK_MAXRES residues)
 * when the output format needs the whole alignment in memory
 * (cfg->do_oneblock: --ileaved or an --outformat other than Stockholm
 * or Pfam). Names the option and what to do instead. Used by CM and
 * HMM-only alignment, serial and MPI (brief 26_0821-193).
 */
static const char *
oneblock_errmsg(const ESL_GETOPTS *go)
{
  static char msg[512];
  char        opt[128];

  if (esl_opt_GetBoolean(go, "--ileaved")) snprintf(opt, sizeof(opt), "--ileaved");
  else                                     snprintf(opt, sizeof(opt), "--outformat %s", esl_opt_GetString(go, "--outformat"));
  snprintf(msg, sizeof(msg), "the sequence file has more than %d sequences or about %d residues, too many for %s, which needs the whole alignment in memory. Remove %s to get Stockholm output with one line per sequence, and convert it afterwards with `easel reformat` if needed.",
           CMALIGN_MAX_NSEQ, eslSQFILE_BLOCK_MAXRES, opt, opt);
  return msg;
}

static void
serial_master(ESL_GETOPTS *go, struct cfg_s *cfg)
{
  int             status;                /* Easel status */
  char            errbuf[eslERRBUFSIZE]; /* for printing error messages */
  CM_t           *cm = NULL;             /* a CM */
  int             i, k;                  /* counter over parsetrees and workers */
  int             nali;                  /* index of the (possibly temporary) alignment we are working on */
  int             nseq_cur;              /* number of sequences in current alignment */
  int             nseq_aligned;          /* number of sequences so far aligned */
  int             do_sample;             /* TRUE if we're sampling alignments (--sample) */
  ESL_RANDOMNESS *r = NULL;              /* RNG, used only if --sample */

  /* variables related to output, we may use a tmpfile if seqfile is large */
  int      use_tmpfile;              /* print out current alignment to tmpfile? */
  int      created_tmpfile = FALSE;  /* TRUE if we've created a tmp file for current CM */
  char tmpfile[32] = "esltmpXXXXXX"; /* name of the tmpfile */
  CM_ALNDATA **merged_dataA = NULL;  /* array of all CM_ALNDATA pointers for current alignment */
  int          merged_data_idx = 0;  /* index in merged_dataA */
  int          nmerged;              /* size of merged_dataA */

  /* variables related to reading sequence blocks */
  int            sstatus = eslOK;  /* status from esl_sq_ReadBlock() */
  ESL_SQ_BLOCK  *sq_block;         /* a sequence block */
  ESL_SQ_BLOCK  *nxt_sq_block;     /* sequence block for next loop iteration */
  int            reached_eof;      /* TRUE if we've reached EOF in target sequence file */

  /* variables related to --mapali */
  char         *map_file   = NULL; /* name of alignment file from --mapali */
  CM_ALNDATA  **map_dataA  = NULL; /* array of CM_ALNDATA pointers for mapali alignment */
  int           nmap_data  = 0;    /* number of CM_ALNDATA ptrs in map_dataA */
  int           nmap_cur   = 0;    /* number of CM_ALNDATA ptrs to include in current iteration, 0 unless nali==0 */
  char         *map_sscons = NULL; /* SS_cons from mapali, only used if --mapstr */

  /* variables related to threaded implementation */
  int              ncpus     = 0;    /* number of CPUs working */
  ESL_SQ         **init_sqA  = NULL; /* for initializing workers */
  WORKER_INFO     *info      = NULL; /* the worker info */
  int              infocnt   = 0;    /* number of worker infos */
#ifdef HMMER_THREADS
  ESL_THREADS     *threadObj = NULL;
  ESL_WORK_QUEUE  *queue     = NULL;
#endif
  
  /* General notes on {serial,mpi}_master()'s strategy: 
   * 
   * Ideally, we'd read in all sequences, align them all, and output
   * the alignment. But we're worried about running out of memory, so
   * we read in sequence blocks (sq_block) of at most CMALIGN_MAX_NRES
   * (10 Mb) at a time, and process each in turn. (A parsetree is
   * about 25 bytes per residue, so that should be about 250 Mb). If
   * there's more than one such block, we output each to a tmp file
   * and free the parsetrees afterwards so we don't require too much
   * memory. Once finished, we go through the tmp file and merge all
   * the alignments within it into a single one (without ever storing
   * all of them simultaneously) and output it to the standard output
   * file. In this case we need to use Pfam (1 line/seq) format so we
   * don't have to store the full alignment/set of parsetrees at
   * once. If there's only one block we just output it to the standard
   * output file in interleaved format (which is what previous
   * versions of cmalign did), no tmp file is needed.
   * 
   * Each sequence in the current block is processed independently,
   * i.e. a workunit for a threaded/MPI worker is a single
   * sequence. We could make a workunit a smaller sequence block so
   * workers wouldn't have to update as much, but empirically it seems
   * there's not too much overhead to the updates and sequence
   * alignment times vary significantly so it's advantageous to have a
   * worker process a single sequence at a time, lest they have
   * multiple difficult sequences in a single block. I originally
   * implemented the strategy of splitting big blocks into smaller
   * ones for the threaded implementation, each of which was an
   * independent unit (r3808) but it was significantly more complex
   * with little to no advantage in speed over this implementation.
   */

  if ((status = init_master_cfg(go, cfg, errbuf)) != eslOK) cm_Fail(errbuf);
  do_sample  = esl_opt_GetBoolean(go, "--sample") ? TRUE : FALSE;
  if(do_sample) { 
    if((r = esl_randomness_Create(esl_opt_GetInteger(go, "--seed"))) == NULL) cm_Fail("out of memory, trying to create RNG");
  }

#ifdef HMMER_THREADS
  ncpus = ESL_MIN(esl_opt_GetInteger(go, "--cpu"), esl_threads_GetCPUCount());
#endif

  /* Read one CM, and make sure there's only one. This fills cfg->abc. */
  status = cm_file_Read(cfg->cmfp, TRUE, &(cfg->abc), &cm);
  if(status != eslOK) cm_Fail(cfg->cmfp->errbuf);
  status = cm_file_Read(cfg->cmfp, TRUE, &(cfg->abc), NULL);
  if(status != eslEOF) cm_Fail("CM file %s does not contain just one CM\n", cfg->cmfp->fname);

  /* The alphabet is known now; read the sequence file in digital mode,
   * since sequences are read into digital blocks. */
  if((status = esl_sqfile_SetDigital(cfg->sqfp, cfg->abc)) != eslOK) cm_Fail("Failed to set sequence file %s to digital mode", cfg->sqfile);

  /* 0-basepair CMs: auto-switch to the fast HMM path (--hmm) unless the
   * user passed --nohmm (an option that needs CM alignment is then an
   * error); then, above CLEN 4000, default to kmerchain bands. Must run
   * before output_header() and initialize_cm() so they see the switched
   * options. */
  maybe_hmm_autoswitch(go, cm);
  if(hmm_autoswitched && hmm_cm_only_option(go) != NULL) cm_Fail(HMM_AUTOSWITCH_OPT_FMT, hmm_cm_only_option(go), cm->name);
  maybe_kmerchain_default(go, cm);
  maybe_cp9env_default(go, cm);
  if(p7padplus_errmsg(go) != NULL) cm_Fail("%s", p7padplus_errmsg(go));
  if(p7ibv_opt_errmsg(go, cm) != NULL) cm_Fail("%s", p7ibv_opt_errmsg(go, cm));

  if(cfg->ofp != stdout) output_header(stdout, go, cfg->cmfile, cfg->sqfile, cm, ncpus);

  /* initialization */
  nali = nseq_cur = nseq_aligned = 0;
  if((status = initialize_cm(go, cfg, errbuf, cm)) != eslOK) cm_Fail(errbuf);

  /* --hmm mode: HMM-only alignment, bypass normal CM alignment pipeline.
   * hmm_master() sets up its own threads and handles all output, so
   * branch before the CM path's set-up below (brief 26_0821-193). */
  if(esl_opt_GetBoolean(go, "--hmm")) {
    hmm_master(go, cfg, cm, ncpus, 0);
    FreeCM(cm);
    return;
  }

#ifdef HMMER_THREADS
  /* initialize thread data */
  if (ncpus > 0) {
      threadObj = esl_threads_Create(&pipeline_thread);
      queue = esl_workqueue_Create(ncpus * 2);
  }
#endif

  infocnt = ESL_MAX(1, ncpus); /* ncpus >= 0: 1 if 0, else ncpus */
  ESL_ALLOC(info, sizeof(WORKER_INFO) * infocnt);

  for (k = 0; k < infocnt; ++k)    {
    info[k].cm          = NULL;
    info[k].dataA       = NULL;
    info[k].n           = 0;
    info[k].mxsize      = esl_opt_GetReal(go, "--mxsize");
    info[k].pass_idx    = esl_opt_GetBoolean(go, "--notrunc") ? PLI_PASS_STD_ANY : PLI_PASS_5P_AND_3P_FORCE;
    info[k].w           = esl_stopwatch_Create();
    info[k].w_tot       = esl_stopwatch_Create();
#ifdef HMMER_THREADS
    info[k].queue  = queue;
#endif
  }
  
#ifdef HMMER_THREADS    
  ESL_ALLOC(init_sqA, sizeof(ESL_SQ *) * ESL_MAX(1, ncpus * 2)); // avoid malloc of 0
  for (k = 0; k < ncpus * 2; k++) {
    init_sqA[k] = NULL;
    if((init_sqA[k] = esl_sq_CreateDigital(cfg->abc)) == NULL)          cm_Fail("Failed to allocate a sequence");
    if((status      = esl_workqueue_Init(queue, init_sqA[k])) != eslOK) cm_Fail("Failed to add sequence to work queue");
  }
#endif

  for (k = 0; k < infocnt; ++k) {
    if((status = cm_Clone(cm, errbuf, &(info[k].cm))) != eslOK) cm_Fail(errbuf);
  }
  reached_eof = FALSE;

  /* include the mapali, if nec */
  if((map_file = esl_opt_GetString(go, "--mapali")) != NULL) { 
    if((status = map_alignment(map_file, cm, esl_opt_GetBoolean(go, "--noss"), errbuf, &map_dataA, &nmap_data, &map_sscons)) != eslOK) cm_Fail("%s", errbuf);
    if(esl_opt_GetBoolean(go, "--mapstr") && map_sscons == NULL) cm_Fail("Failed to read SS_cons for --mapstr from %s", map_file);
  }

  /* Our main loop will loop over reading a single large block
   * (<sq_block>) of sequences, up to about eslSQFILE_BLOCK_MAXRES
   * (1024*1024=1048576) residues, and up to CMALIGN_MAX_NSEQ
   * sequences (10,000), but potentially less if we reach the end of
   * the sequence file first.
   */

  /* Read the first block */
  sq_block = esl_sq_CreateDigitalBlock(CMALIGN_MAX_NSEQ, cfg->abc);
  sstatus = read_sq_block(cfg->sqfp, sq_block, FALSE);
  nxt_sq_block = sq_block; /* special case of first block read */

  while(sstatus == eslOK) { 
    sq_block = nxt_sq_block; /* our current sq_block becomes the one we read on the previous iteration */
    sq_block->first_seqidx = nseq_aligned;
    nseq_cur = sq_block->count;

    /* Before we do any aligning, read the next sequence block, so we
     * can determine if we've reached the end of the seqfile. We need
     * to know this for two reasons:
     *
     * (1) if the first block read above included all sequences (which
     * we won't know until we try to read another block), we don't
     * need to go into memory-saving mode and output to a tmpfile, we
     * can output (in interleaved mode) to the final output file.
     *
     * (2) if do_oneblock (we're trying to output the full alignment
     * as a single block) we need to fail if we still have sequences
     * left, because the sequence file exceeded the size limits. And
     * we want to fail *before* we align all the sequences, so the
     * user isn't cross when the job fails after seemingly going along
     * fine for a while.
     */
    nxt_sq_block = esl_sq_CreateDigitalBlock(CMALIGN_MAX_NSEQ, cfg->abc);
    sstatus = read_sq_block(cfg->sqfp, nxt_sq_block, FALSE);
    if(sstatus == eslEOF) { 
      reached_eof = TRUE; /* nxt_sq_block will not have been filled */
      esl_sq_DestroyBlock(nxt_sq_block); 
    }
    if((! reached_eof) && cfg->do_oneblock) cm_Fail("%s", oneblock_errmsg(go));

    /* align the sequences in the block; start the worker threads only
     * now, so a failure above (an empty sequence in the next block,
     * do_oneblock) exits with no threads running */
#ifdef HMMER_THREADS
    if (ncpus > 0) {
      for (k = 0; k < infocnt; ++k) esl_threads_AddThread(threadObj, &info[k]);
      status = thread_loop(info, errbuf, threadObj, queue, sq_block);
    }
    else status = serial_loop(info, errbuf, sq_block, r);
#else
    status = serial_loop(info, errbuf, sq_block, r);
#endif
    if(status != eslOK) cm_Fail(errbuf);

    /* create a single array of all CM_ALNDATA objects, in original (input) order */
    nmap_cur = (nali == 0) ? nmap_data : 0;
    nmerged  = nseq_cur + nmap_cur;
    ESL_ALLOC(merged_dataA, sizeof(CM_ALNDATA *) * ESL_MAX(1, nmerged)); // avoid malloc of 0
    /* prepend mapali data if nec */
    if(nmap_cur > 0) {
      for(i = 0; i < nmap_cur; i++) merged_dataA[i] = map_dataA[i];
      free(map_dataA); /* don't free the CM_ALNDATA objects, merged_dataA is pointing at them */
      map_dataA = NULL;
    }
    for(k = 0; k < infocnt; ++k) { 
      for(i = 0; i < info[k].n; i++) { 
	merged_data_idx = (info[k].dataA[i]->idx - nseq_aligned) + nmap_cur;
	merged_dataA[merged_data_idx] = info[k].dataA[i];
      }
      /* free dataA pointer from info, but not actual CM_ALNDATA objects, merged_dataA is pointing at them  */
      if(info[k].dataA != NULL) { 
	free(info[k].dataA); 
	info[k].dataA = NULL;
      }
      info[k].n = 0;
    }

    /* output alignment (if do_oneblock we died above if we didn't reach EOF yet) */
    use_tmpfile = (reached_eof && (! created_tmpfile)) ? FALSE : TRUE; /* output to tmpfile only if this is the first alignment and we've aligned all seqs */
    if(use_tmpfile && (! created_tmpfile)) { 
      /* first aln for temporary output file, open the file */	
      if ((status = esl_tmpfile_named(tmpfile, &(cfg->tmpfp))) != eslOK) cm_Fail("Failed to open temporary output file (status %d)", status);
      created_tmpfile = TRUE;
    }
    if((status   = output_alignment(go, cfg, errbuf, cm, (use_tmpfile ? cfg->tmpfp : cfg->ofp), merged_dataA, nseq_cur + nmap_cur, map_sscons)) != eslOK) cm_Fail(errbuf);
    /* optionally output same alignment to regress file */
    if(cfg->rfp != NULL) { 
      if((status = output_alignment(go, cfg, errbuf, cm, cfg->rfp,                              merged_dataA, nseq_cur + nmap_cur, map_sscons)) != eslOK) cm_Fail(errbuf);
    }    
    nali++;
    nseq_aligned += nseq_cur;

    /* output scores to stdout, if -o used */
    if(cfg->ofp != stdout) { 
      if((status =  output_scores(stdout,   cm, errbuf, merged_dataA, nseq_cur + nmap_cur, nmap_cur, cfg->be_verbose)) != eslOK) cm_Fail(errbuf);
    }
    /* output scores to scores file, if --sfp used */
    if(cfg->sfp != NULL) { 
      if(nali == 1) output_header(cfg->sfp, go, cfg->cmfile, cfg->sqfile, cm, ncpus);
      if((status =  output_scores(cfg->sfp, cm, errbuf, merged_dataA, nseq_cur + nmap_cur, nmap_cur, cfg->be_verbose)) != eslOK) cm_Fail(errbuf);
    }

    /* free block and worker data */
    esl_sq_DestroyBlock(sq_block);
    sq_block = NULL;
    for(i = 0; i < nmap_cur; i++) { /* free the mapali seqs if nec */
      if(merged_dataA[i]->sq != NULL) esl_sq_Destroy(merged_dataA[i]->sq); 
    }
    for(i = 0; i < nmerged; i++) { 
      cm_alndata_Destroy(merged_dataA[i], FALSE); /* FALSE: don't free sq's, we just free'd them by destroying the block */
    }
    free(merged_dataA);
  } /* end of outer while loop 'while(sstatus == eslOK)' */
  if     (sstatus == eslEFORMAT) cm_Fail("Parse failed (sequence file %s):\n%s\n", cfg->sqfp->filename, esl_sqfile_GetErrorBuf(cfg->sqfp));
  else if(sstatus == eslEMEM)    cm_Fail("Out of memory");
  else if(sstatus != eslEOF)     cm_Fail("Unexpected error while reading sequence file");

  /* if nec, close tmpfile then merge all alignments in it */
  if(created_tmpfile) { 
    fclose(cfg->tmpfp); /* we're done writing to tmpfp */
    cfg->tmpfp = NULL;
    /* merge all temporary alignments now in cfg->tmpfp, and output merged alignment */
    if((status = create_and_output_final_msa(go, cfg, errbuf, cm, nali, tmpfile, NULL)) != eslOK) cm_Fail(errbuf);
    remove(tmpfile); 
  }
    
  /* finish insert and el files */
  if(cfg->ifp != NULL) { fprintf(cfg->ifp, "//\n"); }
  if(cfg->efp != NULL) { fprintf(cfg->efp, "//\n"); }

  /* clean up */
#ifdef HMMER_THREADS
  if (ncpus > 0) {
    esl_workqueue_Reset(queue); 
    if(init_sqA != NULL) { 
      for (k = 0; k < ncpus * 2; k++) { 
	if(init_sqA[k] != NULL) esl_sq_Destroy(init_sqA[k]);
      }
      free(init_sqA);
      init_sqA = NULL;
    }
    esl_workqueue_Destroy(queue);
    esl_threads_Destroy(threadObj);
  }
  if(init_sqA != NULL) free(init_sqA); /* init_sqA will be NULL if and only if ncpus == 0 */
#endif
  if(r != NULL) esl_randomness_Destroy(r);
  for(k = 0; k < infocnt; ++k) { 
    if(info[k].cm    != NULL) FreeCM(info[k].cm);
    if(info[k].dataA != NULL) free(info[k].dataA);
    if(info[k].w     != NULL) esl_stopwatch_Destroy(info[k].w);
    if(info[k].w_tot != NULL) esl_stopwatch_Destroy(info[k].w_tot);
  }
  free(info);

  if(map_sscons != NULL) free(map_sscons);
  FreeCM(cm);

  return;
  
  ERROR:
  cm_Fail("Memory allocation error.");
  return;
}

/* output_hmm_insert_info()
 *
 * Emit the per-sequence insert-information file (--ifile) for the
 * --hmm alignment path, derived from the p7 traces <tr[]>.
 *
 * This is the trace-based analog of the CM path's ifile writer
 * (Parsetrees2Alignment() -> insertfp emission in cm_parsetree.c).
 * It is ADDITIVE: the CM path is untouched. The output format and
 * semantics are mirrored from the CM path so VADR's
 * vdr_CmalignParseInsertFile() parses both identically:
 *
 *   model line:  "<cm->name> <cm->clen>\n"   (mirrors output_alignment())
 *   per-seq line: "<name> <L> <spos> <epos>  [<mdlpos> <uapos> <inslen>]...\n"
 *   closing line: "//\n"
 *
 * This writes the per-seq lines of one block of <nseq> sequences
 * aligned to a model of <M> consensus positions; hmm_output_block()
 * writes the model line before the first block, and hmm_master() the
 * closing line after the last.
 *
 * spos/epos = first/last consensus (match) model position the sequence
 * occupies (match-residue based, like the CM path; deletes don't count).
 * Each insert triplet: <mdlpos> = model position after which the insert
 * occurs (0..clen; 0 = before first consensus, clen = after last),
 * <uapos> = unaligned position (1..L) of the first inserted residue,
 * <inslen> = number of inserted residues.
 *
 * The model-position convention exactly matches p7_tracealign_Seqs()'s
 * map_new_msa() (tracealign.c), which produces the .stk this run wrote:
 *   - a run of emitting p7T_N states  -> mdlpos 0   (5' flanking)
 *   - a run of p7T_I states at node k -> mdlpos k   (insert after match k)
 *   - a run of emitting p7T_C states  -> mdlpos clen (3' flanking)
 * so the ifile is a faithful encoding of the alignment in the .stk.
 *
 * Glocal vs local entry/exit is handled implicitly: spos/epos track the
 * first/last p7T_M regardless of how the model was entered (B->M_k or
 * via leading deletes), and the N/C flanking residues become the
 * mdlpos=0 / mdlpos=clen inserts. VADR runs this under -g (UNIGLOCAL).
 *
 * Serial, threaded and MPI runs all write it (the MPI master has the
 * traces too; brief 26_0821-192).
 */
static void
output_hmm_insert_info(FILE *ifp, ESL_SQ **sqarr, P7_TRACE **tr, int nseq, int M)
{
  int idx, z;

  for (idx = 0; idx < nseq; idx++) {
    P7_TRACE *t    = tr[idx];
    int       spos = -1;
    int       epos = -1;

    /* spos/epos: first/last match-state model position (residue-bearing) */
    for (z = 0; z < t->N; z++) {
      if (t->st[z] == p7T_M) {
        if (spos == -1) spos = t->k[z];
        epos = t->k[z];
      }
    }

    fprintf(ifp, "%s %" PRId64 " %d %d", sqarr[idx]->name, sqarr[idx]->n, spos, epos);

    /* Walk the trace once, emitting insert triplets in increasing-mdlpos
     * order (N-term=0, then I_k for k=1..M-1, then C-term=M), which is
     * exactly trace order. Mute (non-emitting) N/C states have i==0 and
     * are skipped; the first emitting state of each flanking run is the
     * one whose predecessor shares the same state type (matching
     * map_new_msa()'s "if (st[z-1]==p7T_N/C)" counting).
     */
    z = 0;
    while (z < t->N) {
      int st = t->st[z];

      if (st == p7T_N && z > 0 && t->st[z-1] == p7T_N) {
        /* 5' flanking run -> mdlpos 0 */
        int first = t->i[z];
        int len   = 0;
        while (z < t->N && t->st[z] == p7T_N) { if (t->i[z] > 0) len++; z++; }
        if (len > 0) fprintf(ifp, "  %d %d %d", 0, first, len);
      }
      else if (st == p7T_I) {
        /* insert after match position k -> mdlpos k */
        int k     = t->k[z];
        int first = t->i[z];
        int len   = 0;
        while (z < t->N && t->st[z] == p7T_I && t->k[z] == k) { len++; z++; }
        fprintf(ifp, "  %d %d %d", k, first, len);
      }
      else if (st == p7T_C && z > 0 && t->st[z-1] == p7T_C) {
        /* 3' flanking run -> mdlpos M (== clen) */
        int first = t->i[z];
        int len   = 0;
        while (z < t->N && t->st[z] == p7T_C) { if (t->i[z] > 0) len++; z++; }
        if (len > 0) fprintf(ifp, "  %d %d %d", M, first, len);
      }
      else z++;
    }

    fprintf(ifp, "\n");
  }
}

/* Score-table values for --hmm alignment, HMMST_N floats per sequence,
 * kept next to that sequence's trace and sent with it by MPI workers.
 * hmm_output_scores() turns them into CM_ALNDATA rows (with tr == NULL)
 * for output_scores(), so --hmm prints the same table as CM mode.
 */
enum { HMMST_SC = 0, HMMST_BANDS, HMMST_ALN, HMMST_TOT, HMMST_MB, HMMST_METHOD, HMMST_RETRY, HMMST_N }; /* METHOD, RETRY: brief 26_0821-197 */

static double
hmm_now(void)
{
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double) t.tv_sec + (double) t.tv_nsec / 1e9;
}

/* hmm_score_bits()
 * Bit score of a p7 alignment score <rawsc> (nats) for the table.
 * Truncation-aware (Tgm) profiles have no N/C/J length model, so <rawsc>
 * is already a pure log-odds score, comparable to CM-mode bit scores; it
 * keeps the truncation penalty, as CM-mode truncated alignment does
 * (see hmm_alignment()). With --notrunc the profile has the usual HMMER
 * length model, which the null score cancels, as in HMMER.
 *
 * In the default banded modes <rawsc> is the Forward score summed over
 * the paths inside the band only, so a narrow band lowers it. This is
 * accepted and documented, not corrected: at genome scale the 0-bp
 * auto-switch's --p7ibv-delta 1000 band put scores 6-124 bits below
 * CM-mode -g on 20 viral genomes (a norovirus genome: 6384.2 at delta
 * 1000, 6423.8 at 20000, 6423.9 unbanded, 6425.6 CM-mode). At Rfam scale
 * the band costs a few bits at most. The alignment is unaffected; only
 * the reported score is (brief 26_0821-122a).
 */
static float
hmm_score_bits(float rawsc, int do_trunc, P7_BG *bg, const ESL_DSQ *dsq, int L)
{
  float nullsc = 0.;
  if (! do_trunc) {
    p7_bg_SetLength(bg, L);
    p7_bg_NullOne(bg, dsq, L, &nullsc);
  }
  return (rawsc - nullsc) / eslCONST_LOG2;
}

static void
hmm_set_stats(float *st, float sc_bits, double t0, double t_aln0, double t1, double mb, int method, int bandretry)
{
  st[HMMST_SC]     = sc_bits;
  st[HMMST_BANDS]  = (float) (t_aln0 - t0);
  st[HMMST_ALN]    = (float) (t1 - t_aln0);
  st[HMMST_TOT]    = (float) (t1 - t0);
  st[HMMST_MB]     = (float) mb;
  st[HMMST_METHOD] = (float) method;    /* small ints, exact as floats */
  st[HMMST_RETRY]  = (float) bandretry;
}

/* hmm_output_scores()
 * Print the --hmm score table wherever CM mode prints its table: to
 * stdout when the alignment goes to a file (-o), and to --sfile, which
 * like CM mode gets the run header first (if <do_sfile_header>; <ncpus>
 * is for that header). Called once per block of <nseq> sequences, the
 * first of which is sequence <idx0> (0..) of the input, as CM mode
 * prints one table per block.
 * Model span (cm from/to) is the first and last match state in each
 * trace; avg pp is the mean posterior probability of the aligned
 * residues (printed as '-' when the trace has none, i.e. --hmmvit).
 */
static int
hmm_output_scores(const ESL_GETOPTS *go, struct cfg_s *cfg, CM_t *cm, char *errbuf, ESL_SQ **sqarr, P7_TRACE **tr, const float *stA, int nseq,
                  int64_t idx0, int do_sfile_header, int ncpus)
{
  int          status;
  CM_ALNDATA **dataA = NULL;
  int          i, z, n;
  double       ppsum;

  if (cfg->ofp == stdout && cfg->sfp == NULL) return eslOK;

  ESL_ALLOC(dataA, sizeof(CM_ALNDATA *) * nseq);
  for (i = 0; i < nseq; i++) dataA[i] = NULL;
  for (i = 0; i < nseq; i++) {
    const float *st = stA + (size_t) i * HMMST_N;
    if ((dataA[i] = cm_alndata_Create()) == NULL) goto ERROR;
    dataA[i]->sq  = sqarr[i];
    dataA[i]->idx = idx0 + i;
    ppsum = 0.; n = 0;
    for (z = 0; z < tr[i]->N; z++) {
      if (tr[i]->st[z] == p7T_M) {
        if (dataA[i]->spos == -1) dataA[i]->spos = tr[i]->k[z];
        dataA[i]->epos = tr[i]->k[z];
      }
      if (tr[i]->pp != NULL && tr[i]->i[z] > 0 && (tr[i]->st[z] == p7T_M || tr[i]->st[z] == p7T_I)) {
        ppsum += tr[i]->pp[z]; n++;
      }
    }
    dataA[i]->pp         = (tr[i]->pp != NULL && n > 0) ? (float) (ppsum / (double) n) : -1.;
    dataA[i]->sc         = st[HMMST_SC];
    dataA[i]->secs_bands = st[HMMST_BANDS];
    dataA[i]->secs_aln   = st[HMMST_ALN];
    dataA[i]->secs_tot   = st[HMMST_TOT];
    dataA[i]->mb_tot     = st[HMMST_MB];
    dataA[i]->mb_peak    = st[HMMST_MB];
    dataA[i]->method     = (int) st[HMMST_METHOD];
    dataA[i]->bandretry  = (int) st[HMMST_RETRY];
    dataA[i]->tau        = -1.;
  }

  if (cfg->ofp != stdout) {
    if ((status = output_scores(stdout,   cm, errbuf, dataA, nseq, 0, cfg->be_verbose)) != eslOK) goto CLEANUP;
  }
  if (cfg->sfp != NULL) {
    if (do_sfile_header) output_header(cfg->sfp, go, cfg->cmfile, cfg->sqfile, cm, ncpus);
    if ((status = output_scores(cfg->sfp, cm, errbuf, dataA, nseq, 0, cfg->be_verbose)) != eslOK) goto CLEANUP;
  }
  status = eslOK;

 CLEANUP:
  for (i = 0; i < nseq; i++) if (dataA[i] != NULL) cm_alndata_Destroy(dataA[i], FALSE);
  free(dataA);
  return status;

 ERROR:
  if (dataA != NULL) {
    for (i = 0; i < nseq; i++) if (dataA[i] != NULL) cm_alndata_Destroy(dataA[i], FALSE);
    free(dataA);
  }
  ESL_FAIL(eslEMEM, errbuf, "out of memory");
}

/* hmm_aligner_Create()
 * Incept: EPN, Tue Nov 10 2026 (w/Claude)
 *
 * Create the per-worker state hmm_align_one() needs, for <cm>
 * configured by initialize_cm() under the options in <go>. Matrices
 * are created when a sequence first needs them, so a run whose band
 * derivers never fall back to a full Viterbi matrix never allocates
 * one. Returns NULL on allocation failure.
 */
static void hmm_aligner_Destroy(HMM_ALIGNER *ha);
static HMM_ALIGNER *
hmm_aligner_Create(const ESL_GETOPTS *go, CM_t *cm)
{
  HMM_ALIGNER *ha = NULL;
  int          status;

  ESL_ALLOC(ha, sizeof(HMM_ALIGNER));
  ha->cm            = cm;
  ha->hmm           = cm->mlp7;
  ha->bg            = NULL;
  ha->gm            = NULL;
  ha->gx            = NULL;
  ha->gxf           = NULL;
  ha->gxb           = NULL;
  ha->do_hmmvit     = (cm->align_opts & CM_ALIGN_P7HMMVIT)    ? TRUE : FALSE;
  ha->do_hmmnoband  = (cm->align_opts & CM_ALIGN_P7HMMNOBAND) ? TRUE : FALSE;
  /* --p7ibv (w/--hmm): derive banded-OA bands via the D&C IBV deriver instead
   * of a full p7_GViterbi + trace, skipping the O(M*L) P7_GMX allocation.
   * CLI validation guarantees --p7ibv only reaches here in banded-OA mode. */
  ha->do_p7ibv      = (cm->p7_use_ibv && ! ha->do_hmmvit && ! ha->do_hmmnoband) ? TRUE : FALSE;
  ha->do_padplus    = (esl_opt_GetSetter(go, "--p7padplus") != eslARG_SETBY_DEFAULT) ? TRUE : FALSE; /* the setter, as in p7padplus_errmsg(): a typed 10 counts (brief 26_0821-225) */
  /* brief 26_0430-182: mirror p7_ibv.c:1793's expression exactly -- the same test
   * used to calibrate p7bpad/node-pad at align-time. Drives both the Tgm
   * profile config and the IBV deriver's do_trunc arg. */
  ha->do_trunc      = (cm->align_opts & CM_ALIGN_TRUNC) ? TRUE : FALSE;
  ha->ibv_delta     = esl_opt_GetInteger(go, "--p7ibv-delta");
  /* brief 26_0526-017 Part A: default base_slab to the knee (memory-only; byte-invariant
   * per gate A1); honor an explicit --p7ibv-base-slab unchanged. */
  ha->ibv_base_slab = esl_opt_IsDefault(go, "--p7ibv-base-slab") ? HMM_P7IBV_KNEE_BASE_SLAB : esl_opt_GetInteger(go, "--p7ibv-base-slab");
  ha->mxsize        = esl_opt_GetReal(go, "--mxsize");

  if ((ha->bg = p7_bg_Create(ha->hmm->abc))                 == NULL) goto ERROR;
  if ((ha->gm = p7_profile_Create(ha->hmm->M, ha->hmm->abc)) == NULL) goto ERROR;

  /* -g: the p7 mode is used only with --notrunc. In truncation-aware
   * alignment (the default) every --hmm alignment uses the Tgm profile
   * (p7_LOCAL + p7_ProfileConfig5PrimeAnd3PrimeTrunc()), with or without
   * -g, because Tgm already is the HMM analog of the CM's glocal truncated
   * alignment: in truncated CM DP every parse, untruncated ones included,
   * leaves ROOT_S through a truncated begin that pays the glocal 5'&3'
   * penalty, 2/(clen*(clen+1)) per fragment (cm_dpalign_trunc.c,
   * cm_trunc.c), and Tgm's local entry, occ[k] / sum_i occ[i]*(M-i+1),
   * is the same per-fragment probability weighted by occupancy. On
   * 0-basepair CMs, where CM and HMM score the same parse, CM-mode
   * `cmalign -g` scores were within a few bits of Tgm's Forward score,
   * with the same spans (brief 26_0821-122). So -g needs no glocal
   * truncated profile of its own; the -g refusal added by brief
   * 26_0526-031 was removed by brief 26_0821-122, and -g is ignored here
   * (see use_glocal_config()), so that cm->mlp7 and the output are the
   * same as without -g.
   * Per-sequence length is set later by hmm_align_one(). */
  if (ha->do_trunc) {
    p7_ProfileConfig(ha->hmm, ha->bg, ha->gm, 400, p7_LOCAL);
    p7_ProfileConfig5PrimeAnd3PrimeTrunc(ha->gm, 400);
  } else {
    p7_ProfileConfig(ha->hmm, ha->bg, ha->gm, 400, esl_opt_GetBoolean(go, "-g") ? p7_UNIGLOCAL : p7_UNILOCAL);
  }
  return ha;

 ERROR:
  hmm_aligner_Destroy(ha);
  return NULL;
}

/* hmm_aligner_Destroy()
 * Incept: EPN, Tue Nov 10 2026 (w/Claude)
 */
static void
hmm_aligner_Destroy(HMM_ALIGNER *ha)
{
  if (ha == NULL) return;
  if (ha->gx  != NULL) p7_gmx_Destroy(ha->gx);
  if (ha->gxf != NULL) p7_gmx_Destroy(ha->gxf);
  if (ha->gxb != NULL) p7_gmx_Destroy(ha->gxb);
  if (ha->gm  != NULL) p7_profile_Destroy(ha->gm);
  if (ha->bg  != NULL) p7_bg_Destroy(ha->bg);
  free(ha);
}

/* hmm_mxsize_check()
 * eslERANGE, with the --mxsize message in <errbuf>, if <needed_mb> > <mxsize>.
 * The full p7 Viterbi matrix's size is cm_p7_ViterbiMxMb(), and the
 * recommended --mxsize cm_MxsizeRecommend(), shared with cm_alndata.c
 * (brief 26_0821-193).
 */
static int
hmm_mxsize_check(double needed_mb, double mxsize, char *errbuf)
{
  if (needed_mb > mxsize)
    return hmm_fail(errbuf, eslERANGE, "HMM-only alignment mx needs %.2f Mb > %.2f Mb limit. Use --mxsize %d.",
                    needed_mb, mxsize, cm_MxsizeRecommend(needed_mb));
  return eslOK;
}

/* hmm_viterbi_trace()
 * Full-matrix p7 Viterbi of <sq> to <ha->gm>, traced into <tr>, growing
 * (or creating) <ha->gx>. The caller has checked --mxsize. Viterbi
 * score (nats) in <*ret_sc>.
 */
static int
hmm_viterbi_trace(HMM_ALIGNER *ha, const ESL_SQ *sq, P7_TRACE *tr, float *ret_sc, char *errbuf)
{
  if      (ha->gx == NULL) { if ((ha->gx = p7_gmx_Create(ha->hmm->M, sq->n)) == NULL) return hmm_fail(errbuf, eslEMEM, "out of memory"); }
  else if (p7_gmx_GrowTo(ha->gx, ha->hmm->M, sq->n) != eslOK)                       return hmm_fail(errbuf, eslEMEM, "out of memory");
  p7_GViterbi(sq->dsq, sq->n, ha->gm, ha->gx, ret_sc);
  p7_trace_Reuse(tr);
  /* p7_GTrace() never returns an empty trace; its failures are
   * exceptions. The unbanded-OA fallback that used to follow
   * could not run and was removed (brief 26_0821-163). */
  if (p7_GTrace(sq->dsq, sq->n, ha->gm, ha->gx, tr) != eslOK)
    return hmm_fail(errbuf, eslFAIL, "p7_GTrace() failed for sequence %s", sq->name);
  return eslOK;
}

/* hmm_align_one()
 * Incept: EPN, Tue Nov 10 2026 (w/Claude)
 *
 * Align one sequence <sq> in HMM-only mode with aligner <ha>: the
 * trace goes in <tr> (created by the caller, with PP unless --hmmvit),
 * the HMMST_N score-table values in <st>. The serial, threaded and MPI
 * worker paths all call this, so they align identically (brief
 * 26_0821-192; they used to carry three copies of this code, and the
 * MPI worker's had lost the IBV bands and the no-parse retry).
 *
 * Three sub-modes:
 *   --hmmvit:    Viterbi trace (fastest, least accurate)
 *   --hmmnoband: unbanded optimal accuracy alignment
 *   default:     banded optimal accuracy alignment, in bands from the
 *                IBV deriver (--p7ibv) or kmerchain (--p7kmerchain, with
 *                its IBV no-anchor fallback and, last, a Viterbi-trace
 *                band). One of the two is always set: hmm_ibv_default()
 *                and maybe_kmerchain_default() choose one if the user
 *                did not (brief 26_0821-200).
 *
 * Returns eslOK, or an error status with the message in <errbuf>
 * (HMM_ERRBUFSIZE): eslERANGE if a matrix would exceed --mxsize.
 */
static int
hmm_align_one(HMM_ALIGNER *ha, const ESL_SQ *sq, P7_TRACE *tr, float *st, char *errbuf)
{
  CM_t       *cm        = ha->cm;
  P7_HMM     *hmm       = ha->hmm;
  int         L         = sq->n;
  int        *i2k       = NULL;
  int        *kmin      = NULL;
  int        *kmax      = NULL;
  int        *nodepad   = NULL;
  int         ncells    = 0;
  int         pad       = 30;
  int         ckpt_mode = P7B_OAMEM_CKPTPP;  /* brief 26_0628-081: engine picked by the preflight below */
  CM_P7_DECSTATS decst;                       /* brief 26_0821-141: decode counts for --devdiag */
  CM_P7_GBANDS  *bnd       = NULL;
  CM_P7_GMXB    *bxb       = NULL;
  P7_TRACE   *vtr       = NULL;
  const char *band_src  = NULL;                       /* brief 26_0821-096: deriver of the band, for the no-parse fallback */
  int         band_is_ibv     = FALSE;                /* brief 26_0821-096: band already from IBV => no further fallback */
  int         noparse_retried = FALSE;                /* brief 26_0821-096 */
  double      t0        = hmm_now();
  double      t_aln0    = t0;
  double      mb        = 0.;                         /* score-table memory: largest DP Mb allocated at once (brief 26_0821-197) */
  double      vit_mb    = 0.;                         /* the full Viterbi matrix, if this sequence used one; kept during banded OA */
  int         method;                                 /* CM_ALNMETHOD_HMM_*, for --verbose */
  int         bandretry = 0;                          /* CM_BANDRETRY_IBV if the no-parse retry ran */
  float       sc, fwdsc, oasc, raw = 0.;
  char        derrbuf[eslERRBUFSIZE];                 /* the band derivers' messages */
  int         status;

  errbuf[0] = '\0';

  /* brief 26_0430-182 Part A: p7_ReconfigLength() unconditionally overwrites
   * xsc[N/C/J][MOVE|LOOP], which would clobber the Tgm -eslINFINITY
   * N->N/C->C loop-disable set by p7_ProfileConfig5PrimeAnd3PrimeTrunc().
   * Re-run the Tgm setup per-sequence instead when do_trunc. */
  if (ha->do_trunc) {
    p7_ProfileConfig(hmm, ha->bg, ha->gm, L, p7_LOCAL);
    p7_ProfileConfig5PrimeAnd3PrimeTrunc(ha->gm, L);
  } else {
    p7_ReconfigLength(ha->gm, L);
  }

  /* preflight: check HMM matrix size vs --mxsize before GrowTo.
   * brief 26_0430-266 + 26_0430-268 (fix): the full O(M*L) P7_GMX is allocated by
   * --hmmvit and --hmmnoband. Banded OA's derivers, --p7ibv and --p7kmerchain,
   * skip the full matrix; they are covered by the post-band preflight instead,
   * and kmerchain's Viterbi safety net by its own check below. (Banded OA with
   * plain Viterbi-trace bands, which needed a full matrix, was --hmm's default at
   * CLEN <= 4000 until brief 26_0821-200.) */
  method = ha->do_hmmvit ? CM_ALNMETHOD_HMM_VIT : (ha->do_hmmnoband ? CM_ALNMETHOD_HMM_OA_NB : CM_ALNMETHOD_HMM_OA);
  if (ha->do_hmmvit || ha->do_hmmnoband) {
    mb = ha->do_hmmnoband ? hmm_unbanded_oa_mb(hmm->M, L) : cm_p7_ViterbiMxMb(hmm->M, L); /* brief 26_0821-163: double OA */
    if ((status = hmm_mxsize_check(mb, ha->mxsize, errbuf)) != eslOK) goto ERROR;
    if (! ha->do_hmmnoband) vit_mb = mb;
  }

  if (ha->do_hmmvit) {
    /* --- Viterbi trace --- */
    if ((status = hmm_viterbi_trace(ha, sq, tr, &sc, errbuf)) != eslOK) goto ERROR;
    raw = sc;
  }
  else if (ha->do_hmmnoband) {
    /* --- unbanded optimal accuracy --- */
    if (ha->gxf == NULL && (ha->gxf = p7_gmx_Create(hmm->M, L)) == NULL) { status = hmm_fail(errbuf, eslEMEM, "out of memory"); goto ERROR; }
    if (ha->gxb == NULL && (ha->gxb = p7_gmx_Create(hmm->M, L)) == NULL) { status = hmm_fail(errbuf, eslEMEM, "out of memory"); goto ERROR; }
    p7_trace_Reuse(tr);
    if ((status = hmm_unbanded_oa(sq, ha->gm, ha->gxf, ha->gxb, tr, &fwdsc, errbuf)) != eslOK) goto ERROR;
    raw = fwdsc;
  }
  else {
    /* --- banded optimal accuracy (default) --- */
    if (ha->do_p7ibv) {
      /* IBV D&C deriver: bands straight from cm->fp7, no full P7_GMX. */
      band_src = "--p7ibv"; band_is_ibv = TRUE;
      if (cm->fp7 == NULL || cm->fp7->M != hmm->M)
        { status = hmm_fail(errbuf, eslEINVAL, "--hmm --p7ibv requires cm->fp7 with M matching the ML p7 HMM"); goto ERROR; }
      if ((status = p7_Seq2BandsIBV_dnc(cm, derrbuf, sq->dsq, L,
                                        ha->ibv_delta, ha->ibv_base_slab,
                                        FALSE,        /* do_widen: no widening for --hmm */
                                        ha->do_trunc, /* brief 26_0430-182 Part B: track CM_ALIGN_TRUNC like p7_ibv.c:1793 */
                                        cm->p7_ibv_mode, cm->p7_ibv_width, /* brief 26_0430-140 */
                                        &i2k, &kmin, &kmax, &ncells)) != eslOK)
        { status = hmm_fail(errbuf, status, "p7_Seq2BandsIBV_dnc() failed for sequence %s: %s", sq->name, derrbuf); goto ERROR; }
    }
    else if (! cm->p7_use_kmerchain) {
      /* hmm_ibv_default() and maybe_kmerchain_default() always set one of
       * --p7ibv or --p7kmerchain (brief 26_0821-200) */
      status = hmm_fail(errbuf, eslEINCONCEIVABLE, "HMM banded alignment of sequence %s: no band method (--p7ibv or --p7kmerchain) set", sq->name);
      goto ERROR;
    }
    else {
      /* brief 26_0628-032: k-mer chain deriver, --p7kmerchain
       * (mirrors cm_alndata.c's --p7band dispatch).
       * brief 26_0628-038: do_trunc threaded through, mirroring cm_alndata.c's
       * CM-mode dispatch (cm->align_opts & CM_ALIGN_TRUNC). */
      int k;
      if (cm->flags & CMH_P7NODEPAD) {
        ESL_ALLOC(nodepad, sizeof(int) * (hmm->M + 1));
        for (k = 0; k <= hmm->M; k++) nodepad[k] = cm->p7_cm_nodepad[k] + cm->p7bpad;
      }
      band_src = "--p7kmerchain";
      if ((status = p7_Seq2BandsKmerChain(cm, derrbuf, sq->dsq, L, nodepad,
                                          ha->do_trunc, /* brief 26_0628-038: track CM_ALIGN_TRUNC like cm_alndata.c:558 */
                                          &i2k, &kmin, &kmax, &ncells,
                                          NULL, NULL,
                                          NULL, NULL)) != eslOK) /* 2026-07-11 (brief 26_0430-190 follow-up): bd split not wired for this --hmm path, out of scope */
        { status = hmm_fail(errbuf, status, "p7_Seq2BandsKmerChain() failed for sequence %s: %s", sq->name, derrbuf); goto ERROR; }
      free(nodepad); nodepad = NULL;

      if (ncells == 0 && ! cm->p7_kmerchain_fallback_vit) {
        /* brief 26_0628-047: M-gate/N-gate fired, or no anchor found -- default
         * fallback target is --p7ibv's D&C deriver instead of a
         * Vit-trace band (mir-2807: the old Vit-trace fallback itself
         * landed on the wrong alignment even when the gate correctly
         * fired; --p7ibv is known more accurate). brief 26_0628-050: use
         * cm->p7_ibv_delta (struct default 3000, same value cm_alndata.c's
         * --p7band fallback already uses) rather than --p7ibv-delta's own
         * CLI default (20000) -- 20000 is provably worse than <=10000 on
         * mir-2807 and slightly worse on SNORA16 (a different, higher-
         * scoring-but-wrong HMM registration only becomes reachable at wide
         * deltas). --p7ibv-delta never reaches cm->p7_ibv_delta here:
         * initialize_cm() reads it only with --p7ibv, which is mutually
         * exclusive with --p7kmerchain. So this only changes this
         * fallback's own behavior. */
        band_src = "--p7kmerchain's --p7ibv-mem no-anchor fallback"; band_is_ibv = TRUE;
        if ((status = kmer_gate_p7ibv_fallback(cm, derrbuf, sq->dsq, L, ha->do_trunc,
                                               cm->p7_ibv_delta, ha->ibv_base_slab,
                                               &i2k, &kmin, &kmax, &ncells)) != eslOK)
          { status = hmm_fail(errbuf, status, "kmer_gate_p7ibv_fallback() failed for sequence %s: %s", sq->name, derrbuf); goto ERROR; }
      }
      if (ncells == 0) {
        /* A Viterbi-trace band: the kmerchain ncells==0 fallback when
         * --p7kmerchain-fbvit reverts to the old behavior, and the safety
         * net when the --p7ibv fallback above itself also found nothing
         * usable (mirrors cm_alndata.c's kmerchain->vitband fallback
         * shape). Until brief 26_0821-200 this was also --hmm's default
         * band at CLEN <= 4000. It needs a full Viterbi matrix, so check
         * it against --mxsize first (brief 26_0821-192). */
        int tpos;
        band_src = "p7 Viterbi-trace fallback"; band_is_ibv = FALSE;
        if ((status = hmm_mxsize_check(cm_p7_ViterbiMxMb(hmm->M, L), ha->mxsize, errbuf)) != eslOK) goto ERROR;
        vit_mb = cm_p7_ViterbiMxMb(hmm->M, L);
        free(i2k);  i2k  = NULL;
        free(kmin); kmin = NULL;
        free(kmax); kmax = NULL;
        if ((vtr = p7_trace_Create()) == NULL) { status = hmm_fail(errbuf, eslEMEM, "out of memory"); goto ERROR; }
        if ((status = hmm_viterbi_trace(ha, sq, vtr, &sc, errbuf)) != eslOK) goto ERROR;

        ESL_ALLOC(i2k, sizeof(int) * (L + 1));
        esl_vec_ISet(i2k, (L + 1), -1);
        for (tpos = 0; tpos < vtr->N; tpos++) {
          if (vtr->st[tpos] == p7T_M) {
            int i = vtr->i[tpos];
            int k = vtr->k[tpos];
            if (i >= 1 && i <= L && k >= 1 && k <= hmm->M)
              i2k[i] = k;
          }
        }
        /* brief 26_0821-193: the band's pad is 30 by default. With
         * --p7padplus <n> it is what --p7band's Viterbi-trace band uses
         * (p7_Seq2BandsVit() in cm_alndata.c): each node's pad from the CM
         * plus <n> (cm->p7bpad), or <n> alone if the CM has none. */
        if (ha->do_padplus && (cm->flags & CMH_P7NODEPAD)) {
          ESL_ALLOC(nodepad, sizeof(int) * (hmm->M + 1));
          for (k = 0; k <= hmm->M; k++) nodepad[k] = cm->p7_cm_nodepad[k] + cm->p7bpad;
          status = p7_pins2bands_nodepad(i2k, derrbuf, L, hmm->M, nodepad, 0, 0.75, &kmin, &kmax, &ncells);
          free(nodepad); nodepad = NULL;
        }
        else status = p7_pins2bands(i2k, derrbuf, L, hmm->M, ha->do_padplus ? cm->p7bpad : pad, &kmin, &kmax, &ncells);
        if (status != eslOK)
          { status = hmm_fail(errbuf, status, "p7_pins2bands() failed for sequence %s: %s", sq->name, derrbuf); goto ERROR; }
      }
    }

  HMM_NOPARSE_RETRY: /* brief 26_0821-096: re-entered once with --p7ibv-mem bands after a no-parse band */
    /* brief 26_0821-100: a glocal non-truncated profile can end only at node M,
     * so the band's last row must reach it, whatever built the band. */
    if (! ha->do_trunc && ! p7_IsLocal(ha->gm->mode)) cm_p7_bands_ReachModelEnd(kmax, L, hmm->M);
    if ((status = p7_kbands2gbands(i2k, kmin, kmax, L, hmm->M, &bnd)) != eslOK)
      { status = hmm_fail(errbuf, status, "p7_kbands2gbands() failed for sequence %s", sq->name); goto ERROR; }

    /* brief 26_0430-266: post-band preflight. The banded engines (checkpointed
     * or not) are O(banded cells), known only now that <bnd> exists, whichever
     * deriver built it.
     *
     * brief 26_0628-081: the preflight is what CHOOSES between the two
     * checkpointed engines -- so it always models the engine that actually runs.
     * Policy: keep the O(ncell) RESIDENT posterior while it fits in
     * --mxsize, because it is the faster engine (the double-checkpointed
     * one pays ~1.6-2.0x in the OA stage for two extra O(ncell) recompute
     * passes).  Only when the resident posterior would blow the budget do
     * we drop to the double-checkpointed engine, whose DP term is
     * O(sqrt(nrow)*maxnc) and does not depend on ncell at all.
     * Output is byte-identical either way, so this is purely a
     * memory/wall-clock tradeoff, never an accuracy one. */
    {
      double needed_bytes, ckpt_bytes;
      p7_CheckptBandedOAMemNeeded(bnd, P7B_OAMEM_CKPT, &ckpt_bytes);
      ckpt_mode = (ckpt_bytes / (1024.0 * 1024.0) <= ha->mxsize) ? P7B_OAMEM_CKPT : P7B_OAMEM_CKPTPP;
      p7_CheckptBandedOAMemNeeded(bnd, ckpt_mode, &needed_bytes);
      mb = ESL_MAX(mb, vit_mb + needed_bytes / (1024.0 * 1024.0)); /* brief 26_0821-197: plus the Viterbi matrix, still allocated */
      method = (ckpt_mode == P7B_OAMEM_CKPTPP) ? CM_ALNMETHOD_HMM_OA_CKPT : CM_ALNMETHOD_HMM_OA;
      if ((status = hmm_mxsize_check(needed_bytes / (1024.0 * 1024.0), ha->mxsize, errbuf)) != eslOK) goto ERROR;
    }

    t_aln0 = hmm_now();
    if (ckpt_mode == P7B_OAMEM_CKPTPP) {
      /* brief 26_0628-081: DOUBLE-checkpointed engine.  Same sqrt(nrow)
       * checkpointing as 26_0526-016 below, plus a checkpointed Backward
       * pass so the O(bnd->ncell) resident posterior is gone too: nothing
       * O(ncell) is allocated anywhere in this branch (bxb stays NULL). */
      p7_trace_Reuse(tr);
      if ((status = p7_GCheckptFBDecodeOA_Banded(sq->dsq, L, ha->gm, bnd, tr, &fwdsc, &oasc, &decst)) != eslOK)
        { status = hmm_fail(errbuf, status, "p7_GCheckptFBDecodeOA_Banded() failed for sequence %s", sq->name); goto ERROR; }
    }
    else { /* P7B_OAMEM_CKPT */
      /* brief 26_0526-016: sqrt(nrow)-checkpointed F/B/Decode/OA/traceback.
       * bxb holds the resident posterior; no full F, B, or OA matrix
       * is ever materialized. brief 26_0526-017: bxb uses
       * the compact 2-cell (M,I) pp allocator, ~1/3 smaller than 3-cell. */
      if ((bxb = p7b_pp_Create(bnd)) == NULL)
        { status = hmm_fail(errbuf, eslEMEM, "out of memory in banded HMM posterior matrix of sequence %s (L=%d)", sq->name, L); goto ERROR; }
      if ((status = p7_GCheckptFBDecode_Banded(sq->dsq, L, ha->gm, bxb, &fwdsc, &decst)) != eslOK)
        { status = hmm_fail(errbuf, status, "p7_GCheckptFBDecode_Banded() failed for sequence %s", sq->name); goto ERROR; }
      p7_trace_Reuse(tr);
      if ((status = p7_GCheckptOA_Banded(ha->gm, bxb, tr, &oasc)) != eslOK)
        { status = hmm_fail(errbuf, status, "p7_GCheckptOA_Banded() failed for sequence %s", sq->name); goto ERROR; }
    }

    /* brief 26_0821-096: a non-finite banded Forward total means the band holds
     * no complete parse, and the OA traceback above is garbage. Both
     * engines return eslOK in that case, so test the score here, after
     * whichever one ran. Retry once with --p7ibv-mem bands, else fail; see
     * hmm_noparse_fallback(). */
    hmm_decstats_report(sq, &decst);
    if (! isfinite(fwdsc)) {
      if ((status = hmm_noparse_fallback(cm, sq, ha->do_trunc, ha->ibv_base_slab,
                                         band_is_ibv, band_src, &noparse_retried,
                                         &i2k, &kmin, &kmax, &ncells, errbuf)) != eslOK) goto ERROR;
      cm_p7_gbands_Destroy(bnd); bnd = NULL;
      if (bxb) { cm_p7_gmxb_Destroy(bxb); bxb = NULL; }
      bandretry |= CM_BANDRETRY_IBV;
      goto HMM_NOPARSE_RETRY;
    }
    if (hmm_decode_failed(&decst))
      { status = hmm_fail(errbuf, eslFAIL, HMM_DECODE_FAIL_FMT, sq->name, (long) decst.ndead, (long) decst.nnonfinite, decst.fb_incons); goto ERROR; }
    raw = fwdsc;
  }

  hmm_set_stats(st, hmm_score_bits(raw, ha->do_trunc, ha->bg, sq->dsq, L), t0, t_aln0, hmm_now(), mb, method, bandretry);
  status = eslOK;
  goto CLEANUP;

 ERROR:
  if (errbuf[0] == '\0') hmm_fail(errbuf, status, "out of memory"); /* an ESL_ALLOC() failed */
 CLEANUP:
  free(i2k);
  free(kmin);
  free(kmax);
  free(nodepad);
  if (vtr) p7_trace_Destroy(vtr);
  if (bnd) cm_p7_gbands_Destroy(bnd);
  if (bxb) cm_p7_gmxb_Destroy(bxb);
  return status;
}

/* hmm_fatal()
 * Report a fatal error in HMM-only alignment and exit: through
 * mpi_failure() in an MPI master (so the workers are shut down),
 * cm_Fail() otherwise.
 */
static int hmm_in_mpi = FALSE;   /* TRUE while hmm_master() runs as an MPI master */
static void
hmm_fatal(const char *format, ...)
{
  char    msg[HMM_ERRBUFSIZE];
  va_list ap;

  va_start(ap, format);
  vsnprintf(msg, sizeof(msg), format, ap);
  va_end(ap);
#ifdef HAVE_MPI
  if (hmm_in_mpi) mpi_failure("%s", msg);
#endif
  cm_Fail("%s", msg);
}

/* hmm_map_alignment()
 * Incept: EPN, Tue Nov 10 2026 (w/Claude)
 *
 * --mapali for HMM-only alignment: the alignment the CM was built
 * from, as sequences <*ret_sq> and p7 traces <*ret_tr> (<*ret_n> of
 * each) that reproduce it, as hmmalign --mapali makes them (faux traces
 * from the CM's consensus columns, cm->map). map_alignment() does the
 * checks CM mode does (checksum, map, SS_cons unless --noss) and gives
 * the sequences and the SS_cons for --mapstr (<*ret_ss>); its parse
 * trees are not needed.
 */
static void
hmm_map_alignment(const ESL_GETOPTS *go, CM_t *cm, ESL_SQ ***ret_sq, P7_TRACE ***ret_tr, int *ret_n, char **ret_ss)
{
  const char    *msafile   = esl_opt_GetString(go, "--mapali");
  ESL_ALPHABET  *abc       = (ESL_ALPHABET *) cm->abc; /* removing const'ness to make compiler happy. Safe. */
  ESL_MSAFILE   *afp       = NULL;
  ESL_MSA       *msa       = NULL;
  CM_ALNDATA   **dataA     = NULL;
  int            ndata     = 0;
  char          *ss        = NULL;
  ESL_SQ       **sqA       = NULL;
  P7_TRACE     **trA       = NULL;
  int           *matassign = NULL;
  char           errbuf[eslERRBUFSIZE];
  int            i, cpos;
  int            status;

  if ((status = map_alignment(msafile, cm, esl_opt_GetBoolean(go, "--noss"), errbuf, &dataA, &ndata, &ss)) != eslOK) hmm_fatal("%s", errbuf);
  if (esl_opt_GetBoolean(go, "--mapstr") && ss == NULL) hmm_fatal("Failed to read SS_cons for --mapstr from %s", msafile);

  status = esl_msafile_Open(&abc, msafile, NULL, eslMSAFILE_UNKNOWN, NULL, &afp);
  if (status != eslOK) esl_msafile_OpenFailure(afp, status);
  status = esl_msafile_Read(afp, &msa);
  if (status != eslOK) esl_msafile_ReadFailure(afp, status);
  if (msa->nseq != ndata) hmm_fatal("--mapali: reread %s and found %d sequences, not %d", msafile, msa->nseq, ndata);

  ESL_ALLOC(sqA,       sizeof(ESL_SQ *)   * ndata);
  ESL_ALLOC(trA,       sizeof(P7_TRACE *) * ndata);
  ESL_ALLOC(matassign, sizeof(int)        * (msa->alen + 1));
  esl_vec_ISet(matassign, msa->alen + 1, 0);
  for (cpos = 1; cpos <= cm->clen; cpos++) matassign[cm->map[cpos]] = 1;
  /* The faux core traces may contain D->I and I->D transitions, which only
   * p7_tracealign_Seqs() accepts, so that it reproduces the alignment. */
  if ((status = p7_trace_FauxFromMSA(msa, matassign, p7_DEFAULT, trA)) != eslOK) hmm_fatal("--mapali: failed to make HMM traces of %s", msafile);

  for (i = 0; i < ndata; i++) {
    sqA[i] = dataA[i]->sq;
    cm_alndata_Destroy(dataA[i], FALSE); /* FALSE: keep the sequence */
  }
  free(dataA);
  free(matassign);
  esl_msa_Destroy(msa);
  esl_msafile_Close(afp);

  *ret_sq = sqA;
  *ret_tr = trA;
  *ret_n  = ndata;
  *ret_ss = ss;
  return;

 ERROR:
  hmm_fatal("out of memory");
}

/* hmm_cm_only_option()
 * Incept: EPN, Tue Nov 10 2026 (w/Claude)
 *
 * The name of the first option given in <go> that only CM alignment
 * uses, or NULL: output from a CM parse tree or the CM's structure
 * (--tfile, --elfile, --bpstatus, --bpcons, --bpcov) and
 * tuning of the CM's bands and engines (--tau, --fixedtau, --maxtau,
 * --no-mxesc, --no-mxesc-fixedtau, --ckpt-cykbands). HMM-only alignment
 * can't honor these, and the alignment method must not depend on them,
 * so they are errors in HMM-only mode instead of a silent switch back to
 * the CM or a silent no-op (brief 26_0821-192). They are the
 * HMMOPT_CM_ONLY entries of hmm_cm_opts[], which also makes them Easel
 * incompatibilities of an explicit --hmm (brief 26_0821-193).
 */
static const char *
hmm_cm_only_option(const ESL_GETOPTS *go)
{
  int i;

  for (i = 0; hmm_cm_opts[i].name != NULL; i++)
    if (hmm_cm_opts[i].kind == HMMOPT_CM_ONLY && esl_opt_IsUsed(go, hmm_cm_opts[i].name)) return hmm_cm_opts[i].name;
  return NULL;
}

/* hmm_incompat_list()
 * Incept: EPN, Wed Nov 11 2026 (w/Claude)
 *
 * The Easel incompatibility list of --hmm: every option of
 * hmm_cm_opts[], comma-separated (brief 26_0821-193).
 */
static char *
hmm_incompat_list(void)
{
  static char list[512];
  int         i;

  list[0] = '\0';
  for (i = 0; hmm_cm_opts[i].name != NULL; i++) {
    if (i > 0) strcat(list, ",");
    strcat(list, hmm_cm_opts[i].name);
  }
  return list;
}

/* hmm_output_block()
 * Incept: EPN, Tue Nov 10 2026 (w/Claude)
 *
 * Output one block of HMM-only alignments: <ntot> sequences <sqA> and
 * traces <trA>, the first <nmap> from --mapali, then the block's <n>
 * aligned ones with score-table values <stA> and input index <idx0>
 * onward. The alignment goes to cfg->tmpfp in Pfam format if
 * <use_tmpfile> (the caller merges the blocks, as in CM mode), else to
 * cfg->ofp in the output format. <nali> blocks were output before this
 * one. While the blocks go to the tmpfile, the posteriors of match
 * states are summed into <pp_totp>/<pp_nuse> [1..M] (and <*ret_any_pp>
 * set) for the merged alignment's PP_cons.
 *
 * Output options: --matchonly, --noprob and --miss do what they do in
 * CM mode, as do --mapstr, --dnaout, --ifile, --regress and the score
 * table (-o, --sfile).
 */
static void
hmm_output_block(const ESL_GETOPTS *go, struct cfg_s *cfg, CM_t *cm, ESL_SQ **sqA, P7_TRACE **trA, int ntot, int nmap,
                 const float *stA, int64_t idx0, int nali, int use_tmpfile, const char *map_sscons,
                 double *pp_totp, int *pp_nuse, int *ret_any_pp, int ncpus)
{
  P7_HMM  *hmm   = cm->mlp7;
  ESL_MSA *msa   = NULL;
  int     *useme = NULL;
  char     errbuf[eslERRBUFSIZE];
  int      i, z, cpos, apos;
  int      status;

  if ((status = p7_tracealign_Seqs(sqA, trA, ntot, hmm->M, p7_ALL_CONSENSUS_COLS, hmm, &msa)) != eslOK)
    hmm_fatal("p7_tracealign_Seqs() failed");

  /* "author" (#=GF AU) line, as CM mode's Parsetrees2Alignment() writes it */
  ESL_ALLOC(msa->au, sizeof(char) * (strlen(INFERNAL_VERSION) + 10));
  snprintf(msa->au, strlen(INFERNAL_VERSION) + 10, "Infernal %s", INFERNAL_VERSION);

  /* SS_cons: the CM's consensus structure on the consensus columns (the
   * p7 RF marks them, 1:1 with CM consensus positions), with the
   * pseudoknot letters overlaid as CM mode does (Parsetrees2Alignment(),
   * brief 26_0821-192). */
  if (cm->cmcons != NULL && cm->cmcons->cstr != NULL && msa->rf != NULL) {
    ESL_ALLOC(msa->ss_cons, sizeof(char) * (msa->alen + 1));
    cpos = 0;
    for (apos = 0; apos < msa->alen; apos++) {
      if (msa->rf[apos] != '.' && msa->rf[apos] != '~') {
        /* consensus column */
        msa->ss_cons[apos] = (cpos < cm->clen) ? cm->cmcons->cstr[cpos] : '.';
        if ((cm->flags & CMH_PKNOT) && cpos < cm->clen && isalpha((int) cm->pknot[cpos+1]))
          msa->ss_cons[apos] = cm->pknot[cpos+1];
        cpos++;
      } else {
        msa->ss_cons[apos] = '.';
      }
    }
    msa->ss_cons[msa->alen] = '\0';
    if (cm->flags & CMH_PKNOT) cm_pknot_FixBrokenString(msa->ss_cons, msa->alen);
  }
  /* --mapstr: SS_cons from the --mapali alignment, on the consensus columns */
  if (esl_opt_GetBoolean(go, "--mapstr") && map_sscons != NULL && msa->ss_cons != NULL) {
    cpos = 0;
    for (apos = 0; apos < msa->alen; apos++)
      if ((! esl_abc_CIsGap(cm->abc, msa->rf[apos])) && (! esl_abc_CIsMissing(cm->abc, msa->rf[apos])))
        msa->ss_cons[apos] = map_sscons[cpos++];
  }

  /* --dnaout */
  if (esl_opt_GetBoolean(go, "--dnaout") && cfg->abc_out->type == eslDNA) {
    for (i = 0; i < msa->nseq; i++)
      for (apos = 0; apos < msa->alen; apos++) {
        if (msa->aseq[i][apos] == 'U') msa->aseq[i][apos] = 'T';
        if (msa->aseq[i][apos] == 'u') msa->aseq[i][apos] = 't';
      }
  }

  /* posteriors for the merged alignment's PP_cons, summed as
   * p7_tracealign_Seqs() sums them for one block's */
  if (use_tmpfile) {
    for (i = 0; i < ntot; i++) {
      if (trA[i]->pp == NULL) continue;
      *ret_any_pp = TRUE;
      for (z = 0; z < trA[i]->N; z++)
        if (trA[i]->st[z] == p7T_M) { pp_totp[trA[i]->k[z]] += trA[i]->pp[z]; pp_nuse[trA[i]->k[z]]++; }
    }
  }

  /* --matchonly: consensus columns only */
  if (esl_opt_GetBoolean(go, "--matchonly")) {
    ESL_ALLOC(useme, sizeof(int) * msa->alen);
    for (apos = 0; apos < msa->alen; apos++)
      useme[apos] = ((! esl_abc_CIsGap(cm->abc, msa->rf[apos])) && (! esl_abc_CIsMissing(cm->abc, msa->rf[apos]))) ? TRUE : FALSE;
    if ((status = esl_msa_ColumnSubset(msa, useme)) != eslOK) hmm_fatal("--matchonly: failed to remove insert columns");
    free(useme); useme = NULL;
  }

  /* --miss: as in CM mode, where every truncation-aware alignment (all of
   * them unless --notrunc) has its gaps before the first and after the
   * final residue written as missing data ('~'); not the --mapali rows. */
  if (esl_opt_GetBoolean(go, "--miss") && (cm->align_opts & CM_ALIGN_TRUNC)) {
    for (i = nmap; i < msa->nseq; i++) {
      for (apos = 0; apos < msa->alen; apos++) {
        if (isalpha((int) msa->aseq[i][apos])) break;
        msa->aseq[i][apos] = esl_abc_CGetMissing(cm->abc);
      }
      for (apos = msa->alen-1; apos >= 0; apos--) {
        if (isalpha((int) msa->aseq[i][apos])) break;
        msa->aseq[i][apos] = esl_abc_CGetMissing(cm->abc);
      }
    }
  }

  /* --noprob: no posterior annotation */
  if (esl_opt_GetBoolean(go, "--noprob")) {
    if (msa->pp      != NULL) { esl_Free2D((void **) msa->pp, msa->sqalloc); msa->pp = NULL; }
    if (msa->pp_cons != NULL) { free(msa->pp_cons); msa->pp_cons = NULL; }
  }

  if ((status = esl_msafile_Write((use_tmpfile ? cfg->tmpfp : cfg->ofp), msa, (use_tmpfile ? eslMSAFILE_PFAM : cfg->outfmt))) != eslOK)
    hmm_fatal("Failed to write alignment");
  /* --regress: the same alignment without the author line, as CM mode
   * writes it. --regress requires --ileaved, so there is one block. */
  if (cfg->rfp != NULL && ! use_tmpfile) {
    char *au = msa->au;
    msa->au = NULL;
    status  = esl_msafile_Write(cfg->rfp, msa, cfg->outfmt);
    msa->au = au;
    if (status != eslOK) hmm_fatal("Failed to write --regress alignment");
  }

  /* --ifile, from the p7 traces; the model line before the first block, "//" after the last (hmm_master()) */
  if (cfg->ifp != NULL) {
    if (nali == 0) fprintf(cfg->ifp, "%s %d\n", cm->name, cm->clen); /* as CM mode's output_alignment() */
    output_hmm_insert_info(cfg->ifp, sqA, trA, ntot, hmm->M);
  }

  /* score table, as in CM mode (stdout if -o, and --sfile with the run header first) */
  if ((status = hmm_output_scores(go, cfg, cm, errbuf, sqA + nmap, trA + nmap, stA, ntot - nmap, idx0, (nali == 0), ncpus)) != eslOK) hmm_fatal("%s", errbuf);

  esl_msa_Destroy(msa);
  return;

 ERROR:
  hmm_fatal("out of memory");
}

/* hmm_master()
 * Incept: EPN, Tue Nov 10 2026 (w/Claude)
 *
 * HMM-only alignment mode (--hmm, explicit or auto-switched for a
 * 0-basepair CM). Bypasses the CM alignment pipeline entirely and
 * aligns each sequence to the CM's p7 HMM (hmm_align_one()), serially
 * (<ncpus> 0), in <ncpus> threads, or, as the MPI master (<nproc> > 0),
 * on <nproc>-1 MPI workers. Sequences are read and output in the same
 * blocks as CM mode (CMALIGN_MAX_NSEQ sequences or eslSQFILE_BLOCK_MAXRES
 * residues): one block is written in the output format; more go to a
 * tmpfile in Pfam format and are merged at the end, so memory does not
 * grow with the input (brief 26_0821-192).
 */
static void
hmm_master(ESL_GETOPTS *go, struct cfg_s *cfg, CM_t *cm, int ncpus, int nproc)
{
  int            status;
  char           errbuf[HMM_ERRBUFSIZE];
  int            do_hmmvit       = (cm->align_opts & CM_ALIGN_P7HMMVIT) ? TRUE : FALSE;
  int            hdr_ncpus       = (nproc > 0) ? nproc : ncpus;  /* for the --sfile run header */
  HMM_ALIGNER   *ha              = NULL;  /* serial path's aligner */
  ESL_SQ       **map_sqA         = NULL;  /* --mapali sequences */
  P7_TRACE     **map_trA         = NULL;  /* --mapali traces */
  int            nmap            = 0;     /* number of --mapali sequences */
  char          *map_sscons      = NULL;  /* SS_cons from --mapali, for --mapstr */
  ESL_SQ_BLOCK  *sq_block        = NULL;
  ESL_SQ_BLOCK  *nxt_sq_block    = NULL;
  int            sstatus;
  int            reached_eof     = FALSE;
  ESL_SQ       **sqA             = NULL;  /* this block's sequences, --mapali ones first */
  P7_TRACE     **trA             = NULL;  /* their traces */
  float         *stA             = NULL;  /* score-table values of the block's aligned sequences */
  int            n, ntot, nmap_cur, i, k;
  int64_t        nseq_aligned    = 0;
  int            nali            = 0;
  int            use_tmpfile;
  int            created_tmpfile = FALSE;
  char           tmpfile[32]     = "esltmpXXXXXX";
  double        *pp_totp         = NULL;  /* [1..M] summed match posteriors, for the merged PP_cons */
  int           *pp_nuse         = NULL;  /* [1..M] number of them */
  int            any_pp          = FALSE;
  char          *ppcons          = NULL;  /* merged PP_cons, [0..M-1] */
#ifdef HAVE_MPI
  MPI_WORKERS   *mw              = NULL;  /* the MPI master's workers */
  HMM_MPI_RESULTS mpires;
#endif
#ifdef HMMER_THREADS
  ESL_THREADS    *threadObj      = NULL;
  ESL_WORK_QUEUE *queue          = NULL;
  WORKER_INFO    *winfo          = NULL;
  ESL_SQ        **init_sqA       = NULL;
#endif

  hmm_in_mpi = (nproc > 0) ? TRUE : FALSE;
  if (! (cm->flags & CMH_MLP7)) hmm_fatal("--hmm requires a CM file with an embedded p7 HMM (use cmconvert)");

  if (esl_opt_GetString(go, "--mapali") != NULL) hmm_map_alignment(go, cm, &map_sqA, &map_trA, &nmap, &map_sscons);

  if (nproc == 0) {
#ifdef HMMER_THREADS
    if (ncpus > 0) {
      /* one sequence per work unit, following cmalign's thread_loop pattern */
      threadObj = esl_threads_Create(&hmm_pipeline_thread);
      queue     = esl_workqueue_Create(ncpus * 2);
      ESL_ALLOC(winfo,    sizeof(WORKER_INFO) * ncpus);
      ESL_ALLOC(init_sqA, sizeof(ESL_SQ *)    * ncpus * 2);
      for (k = 0; k < ncpus * 2; k++) {
        if ((init_sqA[k] = esl_sq_CreateDigital(cfg->abc)) == NULL) hmm_fatal("Failed to allocate a sequence");
        if (esl_workqueue_Init(queue, init_sqA[k]) != eslOK)        hmm_fatal("Failed to add sequence to work queue");
      }
      for (k = 0; k < ncpus; k++) {
        winfo[k].queue       = queue;
        winfo[k].cm          = cm;
        winfo[k].dataA       = NULL;
        winfo[k].n           = 0;
        winfo[k].mxsize      = esl_opt_GetReal(go, "--mxsize");
        winfo[k].pass_idx    = 0;
        winfo[k].w           = NULL;
        winfo[k].w_tot       = NULL;
        winfo[k].hmm_tr      = NULL;
        winfo[k].hmm_st      = NULL;
        if ((winfo[k].ha = hmm_aligner_Create(go, cm)) == NULL) hmm_fatal("out of memory");
      }
    }
#endif
    if (ncpus == 0 && (ha = hmm_aligner_Create(go, cm)) == NULL) hmm_fatal("out of memory");
  }

#ifdef HAVE_MPI
  if (nproc > 0) mw = mpi_workers_Create(nproc);
#endif
  ESL_ALLOC(pp_totp, sizeof(double) * (cm->mlp7->M + 1));
  ESL_ALLOC(pp_nuse, sizeof(int)    * (cm->mlp7->M + 1));
  esl_vec_DSet(pp_totp, cm->mlp7->M + 1, 0.);
  esl_vec_ISet(pp_nuse, cm->mlp7->M + 1, 0);

  /* Read the first block; see serial_master() for the block loop's logic */
  sq_block = esl_sq_CreateDigitalBlock(CMALIGN_MAX_NSEQ, cfg->abc);
  sstatus  = read_sq_block(cfg->sqfp, sq_block, hmm_in_mpi);
  if (sstatus == eslEOF) hmm_fatal("No sequences found in %s", cfg->sqfile);
  nxt_sq_block = sq_block;

  while (sstatus == eslOK) {
    sq_block = nxt_sq_block;
    sq_block->first_seqidx = nseq_aligned;
    n = sq_block->count;

    nxt_sq_block = esl_sq_CreateDigitalBlock(CMALIGN_MAX_NSEQ, cfg->abc);
    sstatus = read_sq_block(cfg->sqfp, nxt_sq_block, hmm_in_mpi);
    if (sstatus == eslEOF) {
      reached_eof = TRUE;
      esl_sq_DestroyBlock(nxt_sq_block);
      nxt_sq_block = NULL;
    }
    if ((! reached_eof) && cfg->do_oneblock) hmm_fatal("%s", oneblock_errmsg(go)); /* brief 26_0821-193: through mpi_failure() in an MPI master */

    nmap_cur = (nali == 0) ? nmap : 0;
    ntot     = nmap_cur + n;
    ESL_ALLOC(sqA, sizeof(ESL_SQ *)   * ntot);
    ESL_ALLOC(trA, sizeof(P7_TRACE *) * ntot);
    ESL_ALLOC(stA, sizeof(float)      * HMMST_N * ESL_MAX(1, n));
    esl_vec_FSet(stA, HMMST_N * ESL_MAX(1, n), 0.);
    for (i = 0; i < nmap_cur; i++) { sqA[i] = map_sqA[i]; trA[i] = map_trA[i]; }
    for (i = 0; i < n; i++) {
      sqA[nmap_cur + i] = sq_block->list + i;
      trA[nmap_cur + i] = NULL;
      if (nproc == 0 && (trA[nmap_cur + i] = (do_hmmvit ? p7_trace_Create() : p7_trace_CreateWithPP())) == NULL) hmm_fatal("out of memory");
    }

    /* align the sequences in the block */
    if (nproc > 0) {
#ifdef HAVE_MPI
      mpires.trA = trA + nmap_cur;
      mpires.stA = stA;
      mpi_align_block(mw, sq_block, hmm_mpi_recv_result, &mpires);
#endif
    }
#ifdef HMMER_THREADS
    else if (ncpus > 0) {
      for (k = 0; k < ncpus; k++) {
        winfo[k].hmm_tr = trA + nmap_cur;
        winfo[k].hmm_st = stA;
        esl_threads_AddThread(threadObj, &winfo[k]);
      }
      hmm_thread_loop(&winfo[0], threadObj, queue, sqA + nmap_cur, n);
    }
#endif
    else {
      for (i = 0; i < n; i++)
        if ((status = hmm_align_one(ha, sqA[nmap_cur + i], trA[nmap_cur + i], stA + (size_t) i * HMMST_N, errbuf)) != eslOK) cm_Fail("%s", errbuf);
    }

    /* output (to a tmpfile unless this is the only block) */
    use_tmpfile = (reached_eof && (! created_tmpfile)) ? FALSE : TRUE;
    if (use_tmpfile && (! created_tmpfile)) {
      if ((status = esl_tmpfile_named(tmpfile, &(cfg->tmpfp))) != eslOK) hmm_fatal("Failed to open temporary output file (status %d)", status);
      created_tmpfile = TRUE;
    }
    hmm_output_block(go, cfg, cm, sqA, trA, ntot, nmap_cur, stA, nseq_aligned, nali, use_tmpfile, map_sscons,
                     pp_totp, pp_nuse, &any_pp, hdr_ncpus);
    nali++;
    nseq_aligned += n;

    /* free the block, its traces, and (after the first block) the --mapali data */
    for (i = nmap_cur; i < ntot; i++) if (trA[i] != NULL) p7_trace_Destroy(trA[i]);
    if (nmap_cur > 0) {
      for (i = 0; i < nmap; i++) { p7_trace_Destroy(map_trA[i]); esl_sq_Destroy(map_sqA[i]); }
      free(map_trA); map_trA = NULL;
      free(map_sqA); map_sqA = NULL;
    }
    free(sqA); sqA = NULL;
    free(trA); trA = NULL;
    free(stA); stA = NULL;
    esl_sq_DestroyBlock(sq_block);
    sq_block = NULL;
  }
  if      (sstatus == eslEFORMAT) hmm_fatal("Parse failed (sequence file %s):\n%s\n", cfg->sqfp->filename, esl_sqfile_GetErrorBuf(cfg->sqfp));
  else if (sstatus == eslEMEM)    hmm_fatal("Out of memory");
  else if (sstatus != eslEOF)     hmm_fatal("Unexpected error while reading sequence file");

#ifdef HAVE_MPI
  /* done with all blocks: stop the workers (see mpi_workers_Stop()) */
  if (nproc > 0) mpi_workers_Stop(mw);
#endif

  /* if nec, merge the blocks in the tmpfile */
  if (created_tmpfile) {
    fclose(cfg->tmpfp);
    cfg->tmpfp = NULL;
    if (any_pp && ! esl_opt_GetBoolean(go, "--noprob")) {
      ESL_ALLOC(ppcons, sizeof(char) * (cm->mlp7->M + 1));
      for (k = 1; k <= cm->mlp7->M; k++)
        ppcons[k-1] = pp_nuse[k] ? p7_alidisplay_EncodePostProb(pp_totp[k] / (double) pp_nuse[k]) : '.';
      ppcons[cm->mlp7->M] = '\0';
    }
    if ((status = create_and_output_final_msa(go, cfg, errbuf, cm, nali, tmpfile, ppcons)) != eslOK) hmm_fatal("%s", errbuf);
    remove(tmpfile);
  }
  if (cfg->ifp != NULL) fprintf(cfg->ifp, "//\n");

  /* clean up */
#ifdef HMMER_THREADS
  if (threadObj != NULL) {
    esl_workqueue_Reset(queue);
    for (k = 0; k < ncpus * 2; k++) esl_sq_Destroy(init_sqA[k]);
    free(init_sqA);
    esl_workqueue_Destroy(queue);
    esl_threads_Destroy(threadObj);
    for (k = 0; k < ncpus; k++) hmm_aligner_Destroy(winfo[k].ha);
    free(winfo);
  }
#endif
#ifdef HAVE_MPI
  mpi_workers_Destroy(mw);
#endif
  hmm_aligner_Destroy(ha);
  free(pp_totp);
  free(pp_nuse);
  if (ppcons     != NULL) free(ppcons);
  if (map_sscons != NULL) free(map_sscons);
  hmm_in_mpi = FALSE;
  return;

 ERROR:
  hmm_fatal("Memory allocation error in hmm_master()");
}

/* trunc_noparse_msg()
 * Incept: EPN, Mon Nov 16 2026 (w/Claude)
 *
 * The error for a sequence that has no valid truncated alignment: the
 * HMM-banded truncated aligners return eslEAMBIGUOUS when the bands
 * exclude every parse. cmalign used to realign such a sequence in
 * non-truncated mode without saying so; now it stops (brief
 * 26_0821-196). The options suggested depend on how the bands were
 * made, because --mxsize widens only CP9 bands (by limiting the tau
 * ratchet) and --p7padplus does not pad --p7ibv bands. <errbuf> is
 * the aligner's message: if cm_alndata.c skipped the --p7ibv Viterbi
 * band retry for lack of memory, it ends with "use --mxsize <n>", and
 * that <n> is suggested. Writes the message to <msg>, a buffer of
 * <n> bytes, not to errbuf, which is too short for long names.
 */
static char *
trunc_noparse_msg(const CM_t *cm, const char *errbuf, const char *sqname, char *msg, size_t n)
{
  const char *notrunc = "--notrunc (assumes the sequence is not truncated)";
  const char *p;
  int         mx;

  if (! (cm->align_opts & CM_ALIGN_P7BANDED))
    snprintf(msg, n, "sequence %s has no valid truncated alignment within the HMM bands; try a larger --mxsize or a smaller --tau, or %s", sqname, notrunc);
  else if ((cm->p7_use_ibv || cm->p7_use_cp9env) && (p = strstr(errbuf, "use --mxsize ")) != NULL && sscanf(p, "use --mxsize %d", &mx) == 1)
    snprintf(msg, n, "sequence %s has no valid truncated alignment within the HMM bands; try --mxsize %d, or %s", sqname, mx, notrunc);
  else if (cm->p7_use_ibv)
    snprintf(msg, n, "sequence %s has no valid truncated alignment within the HMM bands; try a larger --p7ibv-delta, or %s", sqname, notrunc);
  else if (cm->p7_use_cp9env) /* brief 26_0821-219 */
    snprintf(msg, n, "sequence %s has no valid truncated alignment within the HMM bands; try --hbanded (CP9 HMM bands), or %s", sqname, notrunc);
  else
    snprintf(msg, n, "sequence %s has no valid truncated alignment within the HMM bands; try a larger --p7padplus, or %s", sqname, notrunc);
  return msg;
}

#ifdef HMMER_THREADS
static pthread_mutex_t aln_fail_mutex = PTHREAD_MUTEX_INITIALIZER; /* see pipeline_thread() */
#endif

/* serial_loop(): 
 * 
 * Align all sequences in a sequence block and store parsetrees.
 * 
 * serial_loop() unlike thread_loop() gets a ESL_RANDOMNESS <r> passed
 * in, it is required for sampling alignments with --sample.
 * serial_loop() will always be called if --sample is used, because we
 * enforce that if HMMER_THREADS is defined --cpu 0 must accompany
 * --sample. The reason for this is otherwise the sampled alignments
 * would be affected by the number of threads, since each thread
 * requires its own (separately-seeded) RNG.
 */
static int
serial_loop(WORKER_INFO *info, char *errbuf, ESL_SQ_BLOCK *sq_block, ESL_RANDOMNESS *r)
{
  int status;
  int i;  /* counter over sequences */
  ESL_SQ  *sqp = NULL; /* ptr to a ESL_SQ, only used if there's an error */
  char     msg[1024];  /* error message for a sequence with no valid truncated alignment */

  /* allocate dataA */
  info->n = sq_block->count;
  ESL_ALLOC(info->dataA, sizeof(CM_ALNDATA *) * info->n);
  for(i = 0; i < info->n; i++) info->dataA[i] = NULL;

  for(i = 0; i < info->n; i++) {
    status = DispatchSqAlignment(info->cm, errbuf, sq_block->list + i, sq_block->first_seqidx + i, info->mxsize,
				 TRMODE_UNKNOWN, info->pass_idx, FALSE, /* FALSE: info->cm->cp9b not valid */
				 info->w, info->w_tot, r, &(info->dataA[i]));
    if(status == eslEAMBIGUOUS) cm_Fail("%s", trunc_noparse_msg(info->cm, errbuf, sq_block->list[i].name, msg, sizeof(msg)));
    if(status != eslOK) {
      sqp = (sq_block->list + i);
      fprintf(stderr, "Problem during alignment of sequence %s\n", sqp->name);
      cm_Fail(errbuf);
    }
  }
  return eslOK;
  
 ERROR: 
  ESL_FAIL(status, errbuf, "out of memory");
  return status; /* NEVERREACHED */
}
 
#ifdef HMMER_THREADS
static int
thread_loop(WORKER_INFO *info, char *errbuf, ESL_THREADS *obj, ESL_WORK_QUEUE *queue, ESL_SQ_BLOCK *sq_block)
{
  int      status = eslOK;
  int      i, k;           /* counter over sequences, workers */
  ESL_SQ  *sq;
  void    *new_sq;
  ESL_SQ  *empty_sq;
  int      nworkers = esl_threads_GetWorkerCount(obj);

  esl_workqueue_Reset(queue);
#if DEBUGSERIAL
  printf("master threads reset\n");
#endif

  esl_threads_WaitForStart(obj);

#if DEBUGSERIAL
  printf("master threads started\n");
#endif

  status = esl_workqueue_ReaderUpdate(queue, NULL, &new_sq);
  if (status != eslOK) cm_Fail("Work queue reader failed");

#if DEBUGSERIAL
  printf("master initial update\n");
#endif 

  /* main loop: */
  for(i = 0; i < sq_block->count; i++) { 
    sq    = (ESL_SQ *) new_sq;
    sq    = sq_block->list + i;
    sq->W = sq_block->first_seqidx + i; 
    /* we overload sq->W w/seqidx (the original value is irrelevant in this context) */
    status = esl_workqueue_ReaderUpdate(queue, sq, &new_sq);
    if (status != eslOK) cm_Fail("Work queue reader failed");

#if DEBUGSERIAL
    printf("master internal update\n");
#endif
  }

  /* now send a empty sq to all workers signaling them to stop */
  empty_sq = esl_sq_Create();
  for(k = 0; k < nworkers; k++) { 
    status = esl_workqueue_ReaderUpdate(queue, empty_sq, &new_sq);
    if (status != eslOK) cm_Fail("Work queue reader failed");
#if DEBUGSERIAL
    printf("master termination update\n");
#endif
  }

  status = esl_workqueue_ReaderUpdate(queue, sq, NULL);
#if DEBUGSERIAL
  printf("master final update\n");
#endif

  /* wait for all the threads to complete */
  esl_threads_WaitForFinish(obj);
#if DEBUGSERIAL
  printf("master got finish\n");
#endif

  esl_workqueue_Complete(queue);  
#if DEBUGSERIAL
  printf("master completed\n");
#endif

  esl_sq_Destroy(empty_sq);
  return status;
}

/* pipeline_thread()
 * 
 * Receive a block of sequences from the master, 
 * align them and store their parsetrees.
 */
static void 
pipeline_thread(void *arg)
{
  int           status;
  int           i, j;
  int           workeridx;
  WORKER_INFO  *info;
  ESL_THREADS  *obj;
  ESL_SQ       *sq = NULL;
  void         *new_sq = NULL;
  char          errbuf[eslERRBUFSIZE];
  char          msg[1024];            /* error message for a sequence with no valid truncated alignment */
  int           nalloc    = 0;
  int           allocsize = 1000;
#ifdef HAVE_FLUSH_ZERO_MODE
  /* In order to avoid the performance penalty dealing with sub-normal
   * values in the floating point calculations, set the processor flag
   * so sub-normals are "flushed" immediately to zero.
   * On OS X, need to reset this flag for each thread
   * (see TW notes 05/08/10 for details)
   */
  _MM_SET_FLUSH_ZERO_MODE(_MM_FLUSH_ZERO_ON);
#endif
  obj = (ESL_THREADS *) arg;
  esl_threads_Started(obj, &workeridx);

#if DEBUGSERIAL
  printf("started thread %d\n", workeridx);
#endif

  info = (WORKER_INFO *) esl_threads_GetData(obj, workeridx);

#if DEBUGSERIAL
  printf("got data %d\n", workeridx);
#endif

  status = esl_workqueue_WorkerUpdate(info->queue, NULL, &new_sq);
  if (status != eslOK) cm_Fail("Work queue worker failed\n");

#if DEBUGSERIAL
  printf("initial update %d\n", workeridx);
#endif

  /* loop until all sequences have been processed */
  sq = (ESL_SQ *) new_sq;
  i = 0;
  while (sq->L != -1) {
    /* reallocate info->dataA if necessary */
    if(info->n == nalloc) { 
      ESL_REALLOC(info->dataA, sizeof(CM_ALNDATA *) * (nalloc + allocsize));
      for(j = nalloc; j < info->n + allocsize; j++) info->dataA[j] = NULL;
      nalloc += allocsize;
    }
    status = DispatchSqAlignment(info->cm, errbuf, sq, sq->W, info->mxsize,
				 TRMODE_UNKNOWN, info->pass_idx, FALSE, /* FALSE: info->cm->cp9b not valid */
				 info->w, info->w_tot, NULL, &(info->dataA[i]));
    /* sq->W has been overloaded (its original value is irrelevant in this context).
     * It is now the sequence index, defined in thread_loop() 
     */

    /* Only the first worker to fail prints its error and exits; the
     * mutex is never released, so other failing workers wait here
     * instead of interleaving their messages (brief 26_0821-196). */
    if(status != eslOK) pthread_mutex_lock(&aln_fail_mutex);
    if(status == eslEAMBIGUOUS) cm_Fail("%s", trunc_noparse_msg(info->cm, errbuf, sq->name, msg, sizeof(msg)));
    if(status != eslOK) { 
      fprintf(stderr, "Problem during alignment of sequence %s\n", sq->name);
      cm_Fail(errbuf);
    }

    i++;
    info->n++;

    status = esl_workqueue_WorkerUpdate(info->queue, sq, &new_sq);
    if (status != eslOK) cm_Fail("Work queue worker failed");
    sq = (ESL_SQ *) new_sq;

#if DEBUGSERIAL
    printf("internal update %d sq->L: %" PRId64 "\n", workeridx, sq->L);
#endif
  }

  status = esl_workqueue_WorkerUpdate(info->queue, sq, NULL);
  if (status != eslOK) cm_Fail("Work queue worker failed");
  
#if DEBUGSERIAL
  printf("final update %d\n", workeridx);
#endif

  esl_threads_Finished(obj, workeridx);
  return;

 ERROR: 
  cm_Fail("out of memory");
  return;  /* NEVERREACHED */
}

/* hmm_thread_loop()
 * 
 * Distribute sequences from sqarr[] to worker threads via work queue,
 * one sequence per work unit. Follows thread_loop() pattern but works
 * with a pre-read ESL_SQ** array instead of ESL_SQ_BLOCK.
 * Sequence index is passed via the sq->W overload.
 */
static int
hmm_thread_loop(WORKER_INFO *info, ESL_THREADS *obj, ESL_WORK_QUEUE *queue, ESL_SQ **sqarr, int nseq)
{
  int      status = eslOK;
  int      i, k;
  ESL_SQ  *sq;
  void    *new_sq;
  ESL_SQ  *empty_sq;
  int      nworkers = esl_threads_GetWorkerCount(obj);

  esl_workqueue_Reset(queue);
  esl_threads_WaitForStart(obj);

  status = esl_workqueue_ReaderUpdate(queue, NULL, &new_sq);
  if (status != eslOK) cm_Fail("Work queue reader failed");

  /* main loop: send each sequence to a worker */
  for (i = 0; i < nseq; i++) {
    sq    = sqarr[i];
    sq->W = i;  /* overload W with sequence index */
    status = esl_workqueue_ReaderUpdate(queue, sq, &new_sq);
    if (status != eslOK) cm_Fail("Work queue reader failed");
  }

  /* send empty sq to all workers signaling them to stop */
  empty_sq = esl_sq_Create();
  for (k = 0; k < nworkers; k++) {
    status = esl_workqueue_ReaderUpdate(queue, empty_sq, &new_sq);
    if (status != eslOK) cm_Fail("Work queue reader failed");
  }

  status = esl_workqueue_ReaderUpdate(queue, empty_sq, NULL);

  /* wait for all threads to complete */
  esl_threads_WaitForFinish(obj);
  esl_workqueue_Complete(queue);
  esl_sq_Destroy(empty_sq);

  return status;
}

/* hmm_pipeline_thread()
 *
 * Worker thread for --hmm alignment. Receives sequences from work queue,
 * aligns each with hmm_align_one(), and writes its trace and score-table
 * values directly into the shared arrays at index sq->W.
 * Follows pipeline_thread() pattern.
 */
static void 
hmm_pipeline_thread(void *arg)
{
  int           status;
  int           workeridx;
  WORKER_INFO  *info;
  ESL_THREADS  *obj;
  ESL_SQ       *sq = NULL;
  void         *new_sq = NULL;
  char          errbuf[HMM_ERRBUFSIZE];

#ifdef HAVE_FLUSH_ZERO_MODE
  _MM_SET_FLUSH_ZERO_MODE(_MM_FLUSH_ZERO_ON);
#endif
  obj = (ESL_THREADS *) arg;
  esl_threads_Started(obj, &workeridx);
  info = (WORKER_INFO *) esl_threads_GetData(obj, workeridx);

  status = esl_workqueue_WorkerUpdate(info->queue, NULL, &new_sq);
  if (status != eslOK) cm_Fail("Work queue worker failed");

  /* loop until all sequences have been processed */
  sq = (ESL_SQ *) new_sq;
  while (sq->L != -1) {
    int idx = sq->W;  /* sequence index, overloaded by hmm_thread_loop */

    if ((status = hmm_align_one(info->ha, sq, info->hmm_tr[idx], info->hmm_st + (size_t) idx * HMMST_N, errbuf)) != eslOK) cm_Fail("%s", errbuf);

    status = esl_workqueue_WorkerUpdate(info->queue, sq, &new_sq);
    if (status != eslOK) cm_Fail("Work queue worker failed");
    sq = (ESL_SQ *) new_sq;
  }

  status = esl_workqueue_WorkerUpdate(info->queue, sq, NULL);
  if (status != eslOK) cm_Fail("Work queue worker failed");

  esl_threads_Finished(obj, workeridx);
  return;
}
#endif   /* HMMER_THREADS */

#if HAVE_MPI

/* P7_TRACE MPI serialization for --hmm mode.
 * Pack/unpack a P7_TRACE + sequence index into an MPI buffer.
 * Only the fields needed by p7_tracealign_Seqs() are transmitted:
 * N, st[], k[], i[], pp[] (if present), L, M; plus the sequence's
 * HMMST_N score-table values (see hmm_output_scores()).
 */
static int
hmm_trace_MPIPackSize(P7_TRACE *tr, MPI_Comm comm, int *ret_n)
{
  int n = 0, sz;
  MPI_Pack_size(1,     MPI_LONG_LONG_INT, comm, &sz); n += sz; /* idx     */
  MPI_Pack_size(HMMST_N, MPI_FLOAT,       comm, &sz); n += sz; /* st[]    */
  MPI_Pack_size(1,     MPI_INT,           comm, &sz); n += sz; /* N       */
  MPI_Pack_size(1,     MPI_INT,           comm, &sz); n += sz; /* has_pp  */
  MPI_Pack_size(1,     MPI_INT,           comm, &sz); n += sz; /* L       */
  MPI_Pack_size(1,     MPI_INT,           comm, &sz); n += sz; /* M       */
  MPI_Pack_size(tr->N, MPI_CHAR,          comm, &sz); n += sz; /* st[]    */
  MPI_Pack_size(tr->N, MPI_INT,           comm, &sz); n += sz; /* k[]     */
  MPI_Pack_size(tr->N, MPI_INT,           comm, &sz); n += sz; /* i[]     */
  if (tr->pp != NULL) {
    MPI_Pack_size(tr->N, MPI_FLOAT,       comm, &sz); n += sz; /* pp[]    */
  }
  *ret_n = n;
  return eslOK;
}

static int
hmm_trace_MPIPack(P7_TRACE *tr, int64_t idx, const float *st, char *buf, int n, int *pos, MPI_Comm comm)
{
  int has_pp = (tr->pp != NULL) ? 1 : 0;
  MPI_Pack(&idx,     1,     MPI_LONG_LONG_INT, buf, n, pos, comm);
  MPI_Pack((void *) st, HMMST_N, MPI_FLOAT,    buf, n, pos, comm);
  MPI_Pack(&(tr->N), 1,     MPI_INT,           buf, n, pos, comm);
  MPI_Pack(&has_pp,  1,     MPI_INT,           buf, n, pos, comm);
  MPI_Pack(&(tr->L), 1,     MPI_INT,           buf, n, pos, comm);
  MPI_Pack(&(tr->M), 1,     MPI_INT,           buf, n, pos, comm);
  MPI_Pack(tr->st,   tr->N, MPI_CHAR,          buf, n, pos, comm);
  MPI_Pack(tr->k,    tr->N, MPI_INT,           buf, n, pos, comm);
  MPI_Pack(tr->i,    tr->N, MPI_INT,           buf, n, pos, comm);
  if (has_pp) MPI_Pack(tr->pp, tr->N, MPI_FLOAT, buf, n, pos, comm);
  return eslOK;
}

static int
hmm_trace_MPIUnpack(char *buf, int n, int *pos, MPI_Comm comm, P7_TRACE **ret_tr, int64_t *ret_idx, float *ret_st)
{
  int        status;
  int64_t    idx;
  int        N, has_pp, L, M;
  P7_TRACE  *tr = NULL;

  MPI_Unpack(buf, n, pos, &idx,    1, MPI_LONG_LONG_INT, comm);
  MPI_Unpack(buf, n, pos, ret_st,  HMMST_N, MPI_FLOAT,   comm);
  MPI_Unpack(buf, n, pos, &N,      1, MPI_INT,           comm);
  MPI_Unpack(buf, n, pos, &has_pp, 1, MPI_INT,           comm);
  MPI_Unpack(buf, n, pos, &L,      1, MPI_INT,           comm);
  MPI_Unpack(buf, n, pos, &M,      1, MPI_INT,           comm);

  tr = has_pp ? p7_trace_CreateWithPP() : p7_trace_Create();
  if (tr == NULL) return eslEMEM;
  if ((status = p7_trace_GrowTo(tr, N)) != eslOK) { p7_trace_Destroy(tr); return status; }
  tr->N = N;
  tr->L = L;
  tr->M = M;

  MPI_Unpack(buf, n, pos, tr->st, N, MPI_CHAR,  comm);
  MPI_Unpack(buf, n, pos, tr->k,  N, MPI_INT,   comm);
  MPI_Unpack(buf, n, pos, tr->i,  N, MPI_INT,   comm);
  if (has_pp) MPI_Unpack(buf, n, pos, tr->pp, N, MPI_FLOAT, comm);

  *ret_tr  = tr;
  *ret_idx = idx;
  return eslOK;
}

static int
hmm_trace_MPISend(P7_TRACE *tr, int64_t idx, const float *st, int dest, int tag, MPI_Comm comm, char **buf, int *nalloc)
{
  int   status;
  int   n = 0;
  int   pos;

  hmm_trace_MPIPackSize(tr, comm, &n);
  if (n > *nalloc) {
    void *tmp;
    ESL_RALLOC(*buf, tmp, sizeof(char) * n);
    *nalloc = n;
  }
  pos = 0;
  hmm_trace_MPIPack(tr, idx, st, *buf, n, &pos, comm);
  MPI_Send(*buf, n, MPI_PACKED, dest, tag, comm);
  return eslOK;

 ERROR:
  return eslEMEM;
}

/* MPI_WORKERS and the master's side of the MPI protocol, for CM and
 * HMM-only alignment alike (brief 26_0821-193; HMM-only alignment first
 * used it in brief 26_0821-192):
 *
 *   - Each worker sends one INFERNAL_INITIALREADY_TAG message when it
 *     has set up, then aligns each sequence the master sends it and
 *     sends back the result (INFERNAL_ALNDATA_TAG), until it receives
 *     a NULL dsq, which means the end of the input.
 *   - mpi_align_block() sends a block's sequences to the workers, one
 *     at a time, and receives the results. There is no end-of-block
 *     signal: the workers that are free at the end of a block stay in
 *     <idle> for the next one, and <ready_seen>[wi] records that worker
 *     wi's ready message has been received.
 *   - mpi_workers_Stop(), after the last block, receives the ready
 *     message of every worker that never got a sequence, and sends
 *     each worker the NULL dsq. A worker that failed during set-up
 *     sent an error message instead (and waits to be killed): that
 *     aborts the run with its message.
 *
 * Before, CM mode sent every worker a NULL dsq at the end of each
 * block, and each worker sent a ready message at the start of each.
 * A worker that got no sequence in a block took that NULL for the end
 * of the input and quit; if its ready message was still unreceived,
 * the master sent it a sequence in the next block and waited forever
 * for the result. And each worker's last ready message was never
 * received (Open MPI then prints "unexpected tag-receive descriptor"
 * warnings). Infernal 1.1.5 has the same protocol.
 */

/* mpi_workers_Create()
 * Incept: EPN, Wed Nov 11 2026 (w/Claude)
 */
static MPI_WORKERS *
mpi_workers_Create(int nproc)
{
  MPI_WORKERS *mw = NULL;
  int          status;

  ESL_ALLOC(mw, sizeof(MPI_WORKERS));
  mw->nproc      = nproc;
  mw->idle       = NULL;
  mw->ready_seen = NULL;
  mw->nidle      = 0;
  mw->buf        = NULL;
  mw->nalloc     = 0;
  ESL_ALLOC(mw->idle,       sizeof(int) * nproc);
  ESL_ALLOC(mw->ready_seen, sizeof(int) * nproc);
  esl_vec_ISet(mw->ready_seen, nproc, FALSE);
  return mw;

 ERROR:
  mpi_failure("out of memory");
  return NULL; /* NOTREACHED */
}

/* mpi_workers_Destroy()
 * Incept: EPN, Wed Nov 11 2026 (w/Claude)
 */
static void
mpi_workers_Destroy(MPI_WORKERS *mw)
{
  if (mw == NULL) return;
  free(mw->idle);
  free(mw->ready_seen);
  free(mw->buf);
  free(mw);
}

/* mpi_recv_any()
 * Incept: EPN, Wed Nov 11 2026 (w/Claude)
 *
 * Receive the next message from worker <source> (or MPI_ANY_SOURCE),
 * of any tag, into <mw->buf>, NUL-terminated so that an error message
 * (sent without its '\0' by mpi_failure()) can be printed. Returns the
 * message's size in <*ret_n>, its tag in <*ret_tag> and its sender in
 * <*ret_wi>. An error message from a worker aborts the run with it.
 */
static void
mpi_recv_any(MPI_WORKERS *mw, int source, int *ret_n, int *ret_tag, int *ret_wi)
{
  MPI_Status mpistatus;
  int        n, wi, tag;
  void      *tmp;
  int        status;

  if (MPI_Probe(source, MPI_ANY_TAG, MPI_COMM_WORLD, &mpistatus) != 0) mpi_failure("MPI error receiving a message");
  if (MPI_Get_count(&mpistatus, MPI_PACKED, &n)                   != 0) mpi_failure("MPI get count failed");
  if (mw->buf == NULL || n + 1 > mw->nalloc) { ESL_RALLOC(mw->buf, tmp, sizeof(char) * (n + 1)); mw->nalloc = n + 1; }
  wi  = mpistatus.MPI_SOURCE;
  tag = mpistatus.MPI_TAG;
  MPI_Recv(mw->buf, n, MPI_PACKED, wi, tag, MPI_COMM_WORLD, &mpistatus);
  mw->buf[n] = '\0';
  if (tag == INFERNAL_ERROR_TAG) mpi_failure("MPI client %d raised error:\n%s\n", wi, mw->buf);
  *ret_n   = n;
  *ret_tag = tag;
  *ret_wi  = wi;
  return;

 ERROR:
  mpi_failure("out of memory");
}

/* mpi_align_block()
 * Incept: EPN, Wed Nov 11 2026 (w/Claude)
 *
 * The MPI master's side of aligning one block of sequences: send each
 * sequence (with its name, so that a worker's messages name it as a
 * serial run does) to the next free worker, and pass each result
 * message to <recv_result>(<mw->buf>, its size, <sq_block>, worker,
 * <arg>), which unpacks and stores it, or fails. Returns once every
 * sequence's result is in; the free workers are kept in <mw> for the
 * next block. See MPI_WORKERS for the protocol.
 */
static void
mpi_align_block(MPI_WORKERS *mw, ESL_SQ_BLOCK *sq_block, void (*recv_result)(char *buf, int n, ESL_SQ_BLOCK *sq_block, int wi, void *arg), void *arg)
{
  ESL_SQ *sq;
  int     nworking = 0;
  int     si       = 0;
  int     n, tag, wi;

  /* first the workers left free by the previous block */
  while (mw->nidle > 0 && si < sq_block->count) {
    wi = mw->idle[--mw->nidle];
    sq = sq_block->list + si;
    if (cm_dsq_MPISend(sq->name, sq->dsq, sq->L, sq_block->first_seqidx + si, wi, INFERNAL_DSQ_TAG, MPI_COMM_WORLD, &mw->buf, &mw->nalloc) != eslOK) mpi_failure("problem sending dsq to worker %d", wi);
    nworking++;
    si++;
  }

  while (si < sq_block->count || nworking > 0) {
    mpi_recv_any(mw, MPI_ANY_SOURCE, &n, &tag, &wi);
    if      (tag == INFERNAL_ALNDATA_TAG)      { recv_result(mw->buf, n, sq_block, wi, arg); nworking--; }
    else if (tag == INFERNAL_INITIALREADY_TAG) mw->ready_seen[wi] = TRUE;
    else                                       mpi_failure("Unexpected tag %d from %d\n", tag, wi);

    if (si < sq_block->count) {
      sq = sq_block->list + si;
      if (cm_dsq_MPISend(sq->name, sq->dsq, sq->L, sq_block->first_seqidx + si, wi, INFERNAL_DSQ_TAG, MPI_COMM_WORLD, &mw->buf, &mw->nalloc) != eslOK) mpi_failure("problem sending dsq to worker %d", wi);
      nworking++;
      si++;
    }
    else mw->idle[mw->nidle++] = wi;
  }
}

/* mpi_workers_Stop()
 * Incept: EPN, Wed Nov 11 2026 (w/Claude)
 *
 * After the last block: every worker is free. Receive the ready message
 * of each worker that never got a sequence, so that no message is left
 * unreceived at MPI_Finalize(), then send each worker the NULL dsq that
 * stops it. A worker that failed during set-up sent an error message
 * instead of its ready message: mpi_recv_any() aborts with it, where
 * waiting for the ready message would hang (brief 26_0821-193).
 */
static void
mpi_workers_Stop(MPI_WORKERS *mw)
{
  int wi, n, tag, src;

  for (wi = 1; wi < mw->nproc; wi++) {
    if (! mw->ready_seen[wi]) {
      mpi_recv_any(mw, wi, &n, &tag, &src);
      if (tag != INFERNAL_INITIALREADY_TAG) mpi_failure("Unexpected tag %d from %d\n", tag, src);
      mw->ready_seen[wi] = TRUE;
    }
    if (cm_dsq_MPISend(NULL, NULL, -1, -1, wi, INFERNAL_DSQ_TAG, MPI_COMM_WORLD, &mw->buf, &mw->nalloc) != eslOK) mpi_failure("MPI send failed");
  }
}

/* hmm_mpi_recv_result()
 * Incept: EPN, Tue Nov 10 2026 (w/Claude)
 *
 * mpi_align_block()'s <recv_result> for HMM-only alignment: unpack a
 * worker's trace into <arg>'s trA[i] and its score-table values into
 * stA + i*HMMST_N, i = the sequence's index in <sq_block>.
 */
static void
hmm_mpi_recv_result(char *buf, int n, ESL_SQ_BLOCK *sq_block, int wi, void *arg)
{
  HMM_MPI_RESULTS *res = (HMM_MPI_RESULTS *) arg;
  int              pos = 0;
  int64_t          recv_idx = -1;
  P7_TRACE        *recv_tr  = NULL;
  float            recv_st[HMMST_N];

  if (hmm_trace_MPIUnpack(buf, n, &pos, MPI_COMM_WORLD, &recv_tr, &recv_idx, recv_st) != eslOK) mpi_failure("problem unpacking trace from worker %d", wi);
  recv_idx -= sq_block->first_seqidx;
  if (recv_idx < 0 || recv_idx >= sq_block->count) mpi_failure("worker %d sent a trace for a sequence not in this block", wi);
  res->trA[recv_idx] = recv_tr;
  esl_vec_FCopy(recv_st, HMMST_N, res->stA + (size_t) recv_idx * HMMST_N);
}

/* cm_mpi_recv_result()
 * Incept: EPN, Wed Nov 11 2026 (w/Claude)
 *
 * mpi_align_block()'s <recv_result> for CM alignment: unpack a worker's
 * CM_ALNDATA into <arg>'s merged_dataA[nmap_cur + i], i = the
 * sequence's index in <sq_block>, and point its sq at that sequence
 * (the worker sends everything but the sq).
 */
static void
cm_mpi_recv_result(char *buf, int n, ESL_SQ_BLOCK *sq_block, int wi, void *arg)
{
  CM_MPI_RESULTS *res      = (CM_MPI_RESULTS *) arg;
  CM_ALNDATA     *wkr_data = NULL;
  int             pos      = 0;
  int64_t         i;

  if (cm_alndata_MPIUnpack(buf, n, &pos, MPI_COMM_WORLD, res->abc, &wkr_data) != eslOK) mpi_failure("problem with alignment results received from worker %d", wi);
  i = wkr_data->idx - sq_block->first_seqidx;
  if (i < 0 || i >= sq_block->count) mpi_failure("worker %d sent results for a sequence not in this block", wi);
  res->merged_dataA[res->nmap_cur + i] = wkr_data;
  wkr_data->sq = sq_block->list + i;
}

/* mpi_master()
 * The MPI version of cmalign.
 * Follows standard pattern for a master/worker load-balanced MPI program 
 * (SRE notes J1/78-79).
 * 
 * A master returns eslOK if it's successful.  Errors in an MPI master
 * come in two classes: recoverable and nonrecoverable.  
 * 
 * Recoverable errors include most worker-side errors, and any
 * master-side error that do not affect MPI communication. Error
 * messages from recoverable messages are delayed until we've cleanly
 * shut down the workers. The 
 * 
 * Some worker side errors (such as ESL_ALLOCs) are likely to be 
 * unrecoverable and will almost certainly cause MPI to crash
 * uncleanly, they're only here because I couldn't find a way around
 * them without massive reimplementation. Hopefully they rarely occur.
 * 
 * Unrecoverable errors are master-side errors that may affect MPI
 * communication, meaning we cannot count on being able to reach the
 * workers and shut them down. Unrecoverable errors result in immediate
 * cm_Fail()'s, which will cause MPI to shut down the worker processes
 * uncleanly.
 */
static int
mpi_master(ESL_GETOPTS *go, struct cfg_s *cfg)
{
  int             status;                /* Easel status */
  char            errbuf[eslERRBUFSIZE]; /* for printing error messages */
  CM_t           *cm = NULL;             /* a CM */
  int             i;                     /* counter over parsetrees */
  int             nali;                  /* index of the (possibly temporary) alignment we are working on */
  int             nseq_cur;              /* number of sequences in current alignment */
  int             nseq_aligned;          /* number of sequences so far aligned */
  /* MPI is incompatible with --sample, b/c it would not be reproducible */

  /* variables related to output, we may use a tmpfile if seqfile is large */
  int      use_tmpfile;              /* print out current alignment to tmpfile? */
  int      created_tmpfile = FALSE;  /* TRUE if we've created a tmp file for current CM */
  char tmpfile[32] = "esltmpXXXXXX"; /* name of the tmpfile */
  CM_ALNDATA **merged_dataA = NULL;  /* array of all CM_ALNDATA pointers for current alignment */
  int          nmerged;              /* size of merged_dataA */

  /* variables related to reading sequence blocks */
  int            sstatus = eslOK;  /* status from esl_sq_ReadBlock() */
  ESL_SQ_BLOCK  *sq_block;         /* a sequence block */
  ESL_SQ_BLOCK  *nxt_sq_block;     /* sequence block for next loop iteration */
  int            reached_eof;      /* TRUE if we've reached EOF in target sequence file */

  /* variables related to --mapali */
  char         *map_file   = NULL; /* name of alignment file from --mapali */
  CM_ALNDATA  **map_dataA  = NULL; /* array of CM_ALNDATA pointers for mapali alignment */
  int           nmap_data  = 0;    /* number of CM_ALNDATA ptrs in map_dataA */
  int           nmap_cur   = 0;    /* number of CM_ALNDATA ptrs to include in current iteration, 0 unless nali==0 */
  char         *map_sscons = NULL; /* SS_cons from mapali, only used if --mapstr */

  /* variables related to MPI implementation */
  MPI_WORKERS     *mw = NULL;       /* the workers (see mpi_align_block()) */
  CM_MPI_RESULTS   cmres;           /* where cm_mpi_recv_result() puts a block's results */
  int              nworkers;        /* number of workers */

  /* See 'General notes on {serial,mpi}_master()'s strategy' for details
   * on the code organization here. 
   */

  if ((status = init_master_cfg(go, cfg, errbuf)) != eslOK) mpi_failure(errbuf);
  if(esl_opt_GetBoolean(go, "--sample")) mpi_failure("--sample does not work with in MPI mode (b/c results would not be exactly reproducible)");

  /* Read one CM, and make sure there's only one. This fills cfg->abc. */
  status = cm_file_Read(cfg->cmfp, TRUE, &(cfg->abc), &cm);
  if(status != eslOK) mpi_failure(cfg->cmfp->errbuf);
  status = cm_file_Read(cfg->cmfp, TRUE, &(cfg->abc), NULL);
  if(status != eslEOF) mpi_failure("CM file %s does not contain just one CM\n", cfg->cmfp->fname);

  /* Read the sequence file in digital mode (see serial_master()). */
  if((status = esl_sqfile_SetDigital(cfg->sqfp, cfg->abc)) != eslOK) mpi_failure("Failed to set sequence file %s to digital mode", cfg->sqfile);

  /* 0-basepair CM auto-switch to HMM mode, and the CLEN > 4000 kmerchain
   * default (see maybe_hmm_autoswitch(), maybe_kmerchain_default()); must
   * match the worker's switch so master/worker agree on the dispatch path. */
  maybe_hmm_autoswitch(go, cm);
  if(hmm_autoswitched && hmm_cm_only_option(go) != NULL) mpi_failure(HMM_AUTOSWITCH_OPT_FMT, hmm_cm_only_option(go), cm->name);
  maybe_kmerchain_default(go, cm);
  maybe_cp9env_default(go, cm);
  if(p7padplus_errmsg(go) != NULL) mpi_failure("%s", p7padplus_errmsg(go));
  if(p7ibv_opt_errmsg(go, cm) != NULL) mpi_failure("%s", p7ibv_opt_errmsg(go, cm));

  nworkers  = cfg->nproc - 1;
  if(cfg->ofp != stdout) output_header(stdout, go, cfg->cmfile, cfg->sqfile, cm, nworkers+1);

  /* initialization */
  nali = nseq_cur = nseq_aligned = 0;
  if((status = initialize_cm(go, cfg, errbuf, cm)) != eslOK) mpi_failure(errbuf);

  /* --hmm mode: HMM-only alignment via MPI; hmm_master() streams the
   * blocks to the workers as CM mode does below (brief 26_0821-192). */
  if(esl_opt_GetBoolean(go, "--hmm")) {
    hmm_master(go, cfg, cm, 0, cfg->nproc);
    FreeCM(cm);
    return eslOK;
  }

  reached_eof = FALSE;

  /* include the mapali, if nec */
  if((map_file = esl_opt_GetString(go, "--mapali")) != NULL) { 
    if((status = map_alignment(map_file, cm, esl_opt_GetBoolean(go, "--noss"), errbuf, &map_dataA, &nmap_data, &map_sscons)) != eslOK) mpi_failure("%s", errbuf);
    if(esl_opt_GetBoolean(go, "--mapstr") && map_sscons == NULL) mpi_failure("Failed to read SS_cons for --mapstr from %s", map_file);
  }

  /* Our main loop will loop over reading a single large block
   * (<sq_block>) of sequences, up to eslSQFILE_BLOCK_MAXRES
   * (1024*1024=1048576) residues, and up to CMALIGN_MAX_NSEQ
   * sequences (10,000), but potentially less if we reach the end of
   * the sequence file first.
   */

  mw = mpi_workers_Create(cfg->nproc);

  /* Read the first block */
  sq_block = esl_sq_CreateDigitalBlock(CMALIGN_MAX_NSEQ, cfg->abc);
  sstatus = read_sq_block(cfg->sqfp, sq_block, TRUE);
  nxt_sq_block = sq_block; /* special case of first block read */

#if DEBUGMPI
  printf("master read the first block\n");
#endif 

  while(sstatus == eslOK) { 
    sq_block = nxt_sq_block; /* our current sq_block becomes the one we read on the previous iteration */
    sq_block->first_seqidx = nseq_aligned;
    nseq_cur = sq_block->count;

    /* Before we do any aligning, read the next sequence block, so we
     * can determine if we've reached the end of the seqfile. We need
     * to know this for two reasons:
     *
     * (1) if the first block read above included all sequences (which
     * we won't know until we try to read another block), we don't
     * need to go into memory-saving mode and output to a tmpfile, we
     * can output (in interleaved mode) to the final output file.
     *
     * (2) if do_oneblock (we're trying to output the full alignment
     * as a single block) we need to fail if we still have sequences
     * left, because the sequence file exceeded the size limits. And
     * we want to fail *before* we align all the sequences, so the
     * user isn't cross when the job fails after seemingly going along
     * fine for a while.
     */
    nxt_sq_block = esl_sq_CreateDigitalBlock(CMALIGN_MAX_NSEQ, cfg->abc);
    sstatus = read_sq_block(cfg->sqfp, nxt_sq_block, TRUE);
    if(sstatus == eslEOF) { 
      reached_eof = TRUE; /* nxt_sq_block will not have been filled */
      esl_sq_DestroyBlock(nxt_sq_block); 
    }
    if((! reached_eof) && cfg->do_oneblock) mpi_failure("%s", oneblock_errmsg(go)); /* brief 26_0821-193: abort the workers too */

    /* allocate an array for all CM_ALNDATA objects we'll receive from workers */
    nmap_cur = (nali == 0) ? nmap_data : 0;
    nmerged = nseq_cur + nmap_cur;
    ESL_ALLOC(merged_dataA, sizeof(CM_ALNDATA *) * ESL_MAX(1, nseq_cur + nmap_cur)); // avoid malloc of 0
    /* prepend mapali data if nec */
    if(nmap_cur > 0) {
      for(i = 0; i < nmap_cur; i++) merged_dataA[i] = map_dataA[i];
      free(map_dataA); /* don't free the CM_ALNDATA objects, merged_dataA is pointing at them */
      map_dataA = NULL;
    }
    /* send the block's sequences to the workers and receive their
     * results; no end-of-block signal (see mpi_align_block(); brief
     * 26_0821-193) */
    cmres.merged_dataA = merged_dataA;
    cmres.nmap_cur     = nmap_cur;
    cmres.abc          = cfg->abc;
    mpi_align_block(mw, sq_block, cm_mpi_recv_result, &cmres);

    /* output alignment (if do_oneblock we died above if we didn't reach EOF yet) */
    use_tmpfile = (reached_eof && (! created_tmpfile)) ? FALSE : TRUE; /* output to tmpfile only if this is the first alignment and we've aligned all seqs */
    if(use_tmpfile && (! created_tmpfile)) { 
      /* first aln for temporary output file, open the file */	
      if ((status = esl_tmpfile_named(tmpfile, &(cfg->tmpfp))) != eslOK) mpi_failure("Failed to open temporary output file (status %d)", status);
      created_tmpfile = TRUE;
    }
    if((status   = output_alignment(go, cfg, errbuf, cm, (use_tmpfile ? cfg->tmpfp : cfg->ofp), merged_dataA, nseq_cur + nmap_cur, map_sscons)) != eslOK) cm_Fail(errbuf);
    /* optionally output same alignment to regress file */
    if(cfg->rfp != NULL) { 
      if((status = output_alignment(go, cfg, errbuf, cm, cfg->rfp,                              merged_dataA, nseq_cur + nmap_cur, map_sscons)) != eslOK) mpi_failure(errbuf);
    }    
    nali++;
    nseq_aligned += nseq_cur;

    /* output scores to stdout, if -o used */
    if(cfg->ofp != stdout) { 
      if((status =  output_scores(stdout,   cm, errbuf, merged_dataA, nseq_cur + nmap_cur, nmap_cur, cfg->be_verbose)) != eslOK) mpi_failure(errbuf);
    }
    /* output scores to scores file, if --sfp used */
    if(cfg->sfp != NULL) { 
      if(nali == 1) output_header(cfg->sfp, go, cfg->cmfile, cfg->sqfile, cm, nworkers+1);
      if((status =  output_scores(cfg->sfp, cm, errbuf, merged_dataA, nseq_cur + nmap_cur, nmap_cur, cfg->be_verbose)) != eslOK) mpi_failure(errbuf);
    }

    /* free block and worker data */
    esl_sq_DestroyBlock(sq_block);
    sq_block = NULL;
    for(i = 0; i < nmerged; i++) { 
      cm_alndata_Destroy(merged_dataA[i], FALSE); /* FALSE: don't free sq's, we just free'd them by destroying the block */
    }
    free(merged_dataA);
  } /* end of outer while loop 'while(sstatus == eslOK)' */

  /* done with all sequences/blocks in the sequence file, stop the workers */
  mpi_workers_Stop(mw);
  
  if     (sstatus == eslEFORMAT) mpi_failure("Parse failed (sequence file %s):\n%s\n", cfg->sqfp->filename, esl_sqfile_GetErrorBuf(cfg->sqfp));
  else if(sstatus == eslEMEM)    mpi_failure("Out of memory");
  else if(sstatus != eslEOF)     mpi_failure("Unexpected error while reading sequence file");
    
  /* if nec, close tmpfile then merge all alignments in it */
  if(created_tmpfile) { 
    fclose(cfg->tmpfp); /* we're done writing to tmpfp */
    cfg->tmpfp = NULL;
    /* merge all temporary alignments now in cfg->tmpfp, and output merged alignment */
    if((status = create_and_output_final_msa(go, cfg, errbuf, cm, nali, tmpfile, NULL)) != eslOK) mpi_failure(errbuf);
    remove(tmpfile); 
  }
    
  /* finish insert and el files */
  if(cfg->ifp != NULL) { fprintf(cfg->ifp, "//\n"); }
  if(cfg->efp != NULL) { fprintf(cfg->efp, "//\n"); }

  /* clean up */
  if(map_sscons != NULL) free(map_sscons);
  FreeCM(cm);
  mpi_workers_Destroy(mw);

  return eslOK;
  
  ERROR:
  mpi_failure("Memory allocation error.");
  return status;
}

/* mpi_worker()
 * 
 * Receive sequences from the master, align them and 
 * send CM_ALNDATA results back to master.
 */
static int
mpi_worker(ESL_GETOPTS *go, struct cfg_s *cfg)
{
  int             status;                 /* Easel status */
  char            errbuf[eslERRBUFSIZE];  /* for printing error messages */
  char            msg[1024];              /* error message for a sequence with no valid truncated alignment */
  CM_t           *cm          = NULL;     /* the CM */
  WORKER_INFO     info;                   /* the worker info */
  ESL_SQ         *sq          = NULL;     /* sequence we're aligning */
  ESL_DSQ        *dsq         = NULL;     /* digitial sequence, rec'd from master */
  CM_ALNDATA     *data        = NULL;     /* data we fill for each seq and send back to master */
  int64_t         L, idx;                 /* sequence length, index, rec'd from master */
  char           *mpibuf      = NULL;     /* buffer used to pack/unpack structures */
  int             mpibuf_size = 0;        /* size of the mpibuf                    */
  char           *sqname      = NULL;     /* sequence name, rec'd from master */

  if ((status = init_shared_cfg(go, cfg, errbuf)) != eslOK) mpi_failure(errbuf);
  if(esl_opt_GetBoolean(go, "--sample")) mpi_failure("--sample does not work with in MPI mode (b/c results would not be exactly reproducible)");

  /* Read one CM, and make sure there's only one. This fills cfg->abc. */
  status = cm_file_Read(cfg->cmfp, TRUE, &(cfg->abc), &cm);
  if(status != eslOK) mpi_failure(cfg->cmfp->errbuf);
  status = cm_file_Read(cfg->cmfp, TRUE, &(cfg->abc), NULL);
  if(status != eslEOF) mpi_failure("CM file %s does not contain just one CM\n", cfg->cmfp->fname);

  /* 0-basepair CM auto-switch to HMM mode, and the CLEN > 4000 kmerchain
   * default (see maybe_hmm_autoswitch(), maybe_kmerchain_default()); must
   * match the master's switch so master/worker agree on the dispatch path. */
  maybe_hmm_autoswitch(go, cm);
  maybe_kmerchain_default(go, cm);
  maybe_cp9env_default(go, cm);

  if((status = initialize_cm(go, cfg, errbuf, cm)) != eslOK) mpi_failure(errbuf);

  /* --hmm mode: HMM-only alignment worker. Receives dsqs from the master
   * (see hmm_mpi_align_block()), aligns each with
   * hmm_align_one() (the same code as the serial and threaded paths), and
   * sends the trace and score-table values back.
   */
  if(esl_opt_GetBoolean(go, "--hmm")) {
    HMM_ALIGNER *ha = NULL;
    P7_TRACE    *wtr = NULL;
    float        hst[HMMST_N];
    char         herrbuf[HMM_ERRBUFSIZE];
    char        *wname = NULL;

    if ((ha = hmm_aligner_Create(go, cm)) == NULL) mpi_failure("out of memory");
    /* one start-up message, then sequences until a NULL dsq; there are no
     * block boundaries in HMM-only mode (see hmm_mpi_align_block()) */
    status = eslOK;
    MPI_Send(&status, 1, MPI_INT, 0, INFERNAL_INITIALREADY_TAG, MPI_COMM_WORLD);
    while (1) {
      status = cm_dsq_MPIRecv(0, INFERNAL_DSQ_TAG, MPI_COMM_WORLD, &mpibuf, &mpibuf_size, &dsq, &L, &idx, &wname);
      if     (status == eslOK  && dsq    == NULL)   mpi_failure("problem receiving dsq");
      else if(status == eslEOD && dsq    != NULL)   mpi_failure("problem receiving termination signal");
      else if(status != eslOK  && status != eslEOD) mpi_failure("problem receiving dsq");
      if (dsq == NULL) break;

      /* the master sends the name, so that messages name the sequence as a serial run does (brief 26_0821-193) */
      if ((sq = esl_sq_CreateDigitalFrom(cfg->abc, (wname != NULL) ? wname : "unnamed", dsq, L, NULL, NULL, NULL)) == NULL) mpi_failure("out of memory");
      free(dsq);
      free(wname); wname = NULL;
      if ((wtr = (ha->do_hmmvit ? p7_trace_Create() : p7_trace_CreateWithPP())) == NULL) mpi_failure("out of memory");
      if ((status = hmm_align_one(ha, sq, wtr, hst, herrbuf)) != eslOK) mpi_failure("%s", herrbuf);
      if (hmm_trace_MPISend(wtr, idx, hst, 0, INFERNAL_ALNDATA_TAG, MPI_COMM_WORLD, &mpibuf, &mpibuf_size) != eslOK) mpi_failure("out of memory");
      p7_trace_Destroy(wtr);
      esl_sq_Destroy(sq);
    }
    hmm_aligner_Destroy(ha);
    FreeCM(cm);
    if (mpibuf != NULL) free(mpibuf);
    return eslOK;
  }

  /* initialize our worker info */
  info.cm          = cm;
  info.dataA       = NULL;
  info.n           = 0;
  info.mxsize      = esl_opt_GetReal(go, "--mxsize");
  info.pass_idx    = esl_opt_GetBoolean(go, "--notrunc") ? PLI_PASS_STD_ANY : PLI_PASS_5P_AND_3P_FORCE;
  info.w           = esl_stopwatch_Create();
  info.w_tot       = esl_stopwatch_Create();

  /* Main loop: one ready message, then align each sequence the master
   * sends until it sends a NULL dsq, the end of the input. There are no
   * block boundaries here (see mpi_align_block(); brief 26_0821-193).
   */
  status = eslOK;
  MPI_Send(&status, 1, MPI_INT, 0, INFERNAL_INITIALREADY_TAG, MPI_COMM_WORLD);
#if DEBUGMPI
  printf("worker %d sent initial ready tag to master\n", cfg->my_rank);
#endif 

  while (1) {
    status = cm_dsq_MPIRecv(0, INFERNAL_DSQ_TAG, MPI_COMM_WORLD, &mpibuf, &mpibuf_size, &dsq, &L, &idx, &sqname);
    if     (status == eslOK  && dsq    == NULL)   mpi_failure("problem receiving dsq");
    else if(status == eslEOD && dsq    != NULL)   mpi_failure("problem receiving termination signal");
    else if(status != eslOK  && status != eslEOD) mpi_failure("problem receiving dsq");
    if (dsq == NULL) break; /* master is telling us that we're finished with the sequence file */
#if DEBUGMPI
    printf("worker %d dsq %" PRId64 " of length %" PRId64 " received from master\n", cfg->my_rank, idx, L);
#endif 

    /* create a sequence object from dsq; the master sends the name, so
     * that messages name the sequence as a serial run does */
    if ((sq = esl_sq_CreateDigitalFrom(cfg->abc, (sqname != NULL) ? sqname : "unnamed", dsq, L, NULL, NULL, NULL)) == NULL) mpi_failure("out of memory");
    free(dsq); /* esl_sq_CreateDigitalFrom() makes a copy of dsq */
    free(sqname); sqname = NULL;
      
    /* align the sequence */
    status = DispatchSqAlignment(info.cm, errbuf, sq, idx, info.mxsize, TRMODE_UNKNOWN, info.pass_idx, FALSE, /* FALSE: cm->cp9b not valid */
                                 info.w, info.w_tot, NULL, &data);
      
    if(status == eslEAMBIGUOUS) mpi_failure("%s", trunc_noparse_msg(info.cm, errbuf, sq->name, msg, sizeof(msg)));
    if(status != eslOK) { 
      fprintf(stderr, "Problem during alignment of sequence %s\n", sq->name);
      mpi_failure(errbuf);
    }

    /* pack up the data and send it back to the master (FALSE: don't send data->sq) */
    status = cm_alndata_MPISend(data, FALSE, errbuf, 0, INFERNAL_ALNDATA_TAG, MPI_COMM_WORLD, &mpibuf, &mpibuf_size);
    if(status != eslOK) mpi_failure(errbuf);

    /* clean up old sequence */
    esl_sq_Destroy(sq);
    cm_alndata_Destroy(data, FALSE); /* don't free data->sq, it was pointing at the sq we just free'd */
  }

  if(info.cm    != NULL) FreeCM(info.cm);
  if(info.dataA != NULL) free(info.dataA);
  if(info.w     != NULL) esl_stopwatch_Destroy(info.w);
  if(info.w_tot != NULL) esl_stopwatch_Destroy(info.w_tot);
  if(mpibuf     != NULL) free(mpibuf);

  return eslOK;
}

/* mpi_failure()
 * Generate an error message.  If the clients rank is not 0, a
 * message is created with the error message and sent to the
 * master process for handling.
 */
static void
mpi_failure(char *format, ...)
{
  va_list  argp;
  int      status = eslFAIL;
  int      len;
  int      rank;
  char     str[512];

  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  /* format the error mesg */
  va_start(argp, format);
  len = vsnprintf(str, sizeof(str), format, argp);
  va_end(argp);

  /* make sure the error string is terminated; vsnprintf() returns the
   * untruncated length, so cap <len> at what <str> holds before it is
   * sent (brief 26_0821-196) */
  str[sizeof(str)-1] = '\0';
  if (len < 0 || len > (int) sizeof(str) - 1) len = (int) strlen(str);

  /* if the caller is the master, print the results and abort */
  if (rank == 0)
    {
      fprintf(stderr, "\nError: ");
      fprintf(stderr, "%s", str);
      fprintf(stderr, "\n");
      fflush(stderr);

      MPI_Abort(MPI_COMM_WORLD, status);
      exit(1);
    }
  else
    {
      MPI_Send(str, len, MPI_CHAR, 0, INFERNAL_ERROR_TAG, MPI_COMM_WORLD);
      pause();
    }
}
#endif /*HAVE_MPI*/

static void
process_commandline(int argc, char **argv, ESL_GETOPTS **ret_go, char **ret_cmfile, char **ret_sqfile, int *ret_infmt, int *ret_outfmt)
{
  ESL_GETOPTS *go      = NULL;
  int          infmt   = eslSQFILE_UNKNOWN;
  int          outfmt  = eslMSAFILE_STOCKHOLM;

  /* --hmm's incompatibilities come from hmm_cm_opts[] (brief 26_0821-193) */
  { int i; for (i = 0; options[i].name != NULL; i++) if (strcmp(options[i].name, "--hmm") == 0) options[i].incompat_opts = hmm_incompat_list(); }
  if ((go = esl_getopts_Create(options))     == NULL)     esl_fatal("Internal failure creating options object");
  if (esl_opt_ProcessEnvironment(go)         != eslOK)  { esl_fprintf(stderr, "Failed to process environment: %s\n", go->errbuf);  goto ERROR; } // ERROR block here puts additional useful
  if (esl_opt_ProcessCmdline(go, argc, argv) != eslOK)  { esl_fprintf(stderr, "Failed to parse command line: %s\n",  go->errbuf);  goto ERROR; } // user-directed cmdline usage stuff to stderr
  if (esl_opt_VerifyConfig(go)               != eslOK)  { esl_fprintf(stderr, "Failed to parse command line: %s\n",  go->errbuf);  goto ERROR; }

  // "brief" help format:
  if (esl_opt_GetBoolean(go, "-h") || esl_opt_GetBoolean(go, "--devhelp"))
    {
      if (argc != 2) esl_fatal("Incorrect usage: to get brief help, use -h (or --devhelp) alone");

      cm_banner(stdout, "cmalign", banner);  // use progname not argv[0]: versioning, not invocation
      esl_usage(stdout, argv[0], usage);     // whereas this is invocation

      esl_printf("\nBasic options:\n");                                     esl_opt_DisplayHelp(stdout, go, 1, 2, 100); /* 1= group; 2 = indentation; 100=textwidth*/
      esl_printf("\nOptions controlling alignment algorithm:\n");           esl_opt_DisplayHelp(stdout, go, 2, 2, 100);
      esl_printf("\nOptions controlling speed and memory requirements:\n"); esl_opt_DisplayHelp(stdout, go, 3, 2, 100);
      esl_printf("\nOptional output files:\n");                             esl_opt_DisplayHelp(stdout, go, 4, 2, 100);
      esl_printf("\nOther options:\n");                                     esl_opt_DisplayHelp(stdout, go, 5, 2, 100);
      if (esl_opt_GetBoolean(go, "--devhelp")) {
        esl_printf("\nDeveloper options:\n");                               esl_opt_DisplayHelp(stdout, go, 7, 2, 100);
      }
      esl_printf("\nSequence input formats:   FASTA, GenBank\n");
      esl_printf("Alignment output formats: Stockholm, Pfam, AFA (aligned FASTA), A2M, Clustal, PHYLIP\n");
      exit(0);
    }

  // versioning info
  if (esl_opt_GetBoolean(go, "--version"))
    {
      if (argc != 2) esl_fatal("Incorrect usage: to get version info, use --version alone");
      esl_printf("%s %s\n", "cmalign", INFERNAL_VERSION);  // use progname here: versioning, not invocation
      exit(0);
    }

  /* --devdiag: developer diagnostics on */
  if (esl_opt_GetBoolean(go, "--devdiag")) cm_SetStageVerbose(TRUE);

  if (esl_opt_ArgNumber(go)                 != 2)     { esl_fprintf(stderr, "Incorrect number of command line arguments.\n");      goto ERROR; }
  if ((*ret_cmfile = esl_opt_GetArg(go, 1)) == NULL)  { esl_fprintf(stderr, "Failed to get <cmfile> argument on command line.\n");  goto ERROR; }
  if ((*ret_sqfile = esl_opt_GetArg(go, 2)) == NULL)  { esl_fprintf(stderr, "Failed to get <seqfile> argument on command line.\n"); goto ERROR; }

  if (strcmp(*ret_cmfile, "-") == 0 && strcmp(*ret_sqfile, "-") == 0) {
    esl_fprintf(stderr, "\nERROR: Either <cmfile> or <seqfile> may be '-' (to read from stdin), but not both.\n");
    goto ERROR;
  }

  /* If caller declared an input format, decode it */
  if (esl_opt_IsOn(go, "--informat")) {
    infmt = esl_sqfile_EncodeFormat(esl_opt_GetString(go, "--informat"));
    if (infmt == eslSQFILE_UNKNOWN) {
      esl_fprintf(stderr, "\nERROR: %s is not a recognized input sequence file format\n\n", esl_opt_GetString(go, "--informat"));
      goto ERROR;
    }
  }

  /* Determine output alignment file format */
  outfmt = esl_msafile_EncodeFormat(esl_opt_GetString(go, "--outformat"));
  if (outfmt == eslMSAFILE_UNKNOWN) {
    esl_fprintf(stderr, "\nERROR: %s is not a recognized output MSA file format\n\n", esl_opt_GetString(go, "--outformat"));
    goto ERROR;
  }

  /* Check for incompatible option combinations too complex for esl_getopts to enforce during declaration */

#ifdef HMMER_THREADS
  /* if --sample, enforce that --cpu 0 is used if HMMER_THREADS, otherwise number of threads would
   * affect the sampled alignments (each thread requires its own RNG) 
   */
  if (esl_opt_GetBoolean(go, "--sample")) { 
    if((! esl_opt_IsUsed(go, "--cpu")) || 
       (  esl_opt_IsUsed(go, "--cpu") && (esl_opt_GetInteger(go, "--cpu") != 0))) { 
      esl_fprintf(stderr, "\nERROR: --sample requires --cpu 0\n");
      goto ERROR;
    }
  }
#endif /* HMMER_THREADS */
#ifdef HAVE_MPI
  /* --sample is incompatible with --mpi b/c sampled parsetrees would be dependent
   * on number of workers (each of which needs its own (separately seeded) RNG)
   */
  if (esl_opt_GetBoolean(go, "--sample") && esl_opt_IsUsed(go, "--mpi")) {
    esl_fprintf(stderr, "\nERROR: --sample is incompatible with --mpi\n");
    goto ERROR;
  }	
#endif /* HAVE_MPI */  

  /* --verbose only makes sense in combination with -o or --sfile, 
   * because if neither is used, scores are not output.
   */
  if (esl_opt_GetBoolean(go, "--verbose") && (! esl_opt_IsUsed(go, "-o")) && (! esl_opt_IsUsed(go, "--sfile"))) {
    esl_fprintf(stderr, "\nERROR: --verbose only makes sense in combination with -o or --sfile\n");
    goto ERROR;
  }	

  /* Finally, check for incompatible option combinations that
   * esl_getopts can handle, but that would require an error message
   * like: "Option 'x' is incompatible with options
   * y1,y2,y3,y4....yn", where there's so many y's that the message is
   * truncated because errbuf runs out of space. As a workaround we
   * laboriously check for all incompatible options of that type here.
   */
  if(esl_opt_IsUsed(go, "--small")) {
    if((! esl_opt_IsUsed(go, "--cyk")) || (! esl_opt_IsUsed(go, "--noprob")) || (! esl_opt_IsUsed(go, "--nonbanded")) || (! esl_opt_IsUsed(go, "--notrunc"))) {
      esl_fprintf(stderr, "Failed to parse command line: Option --small requires --cyk, --noprob, --nonbanded, --notrunc\n");
      goto ERROR;
    }
  }

  /* --p7ibv only derives bands; it needs an anchor mode to use them:
   * --p7band (CM-side banded alignment) or --hmm (HMM-only banded OA).
   */
  if(esl_opt_GetBoolean(go, "--p7ibv") && (! esl_opt_GetBoolean(go, "--p7band")) && (! esl_opt_GetBoolean(go, "--hmm"))) {
    puts("\nERROR: --p7ibv requires --p7band or --hmm\n");
    goto ERROR;
  }
  /* --hmm --p7ibv is the banded-OA HMM sub-mode; reject the other --hmm
   * sub-modes (Viterbi-trace and unbanded full OA) in combination with it.
   */
  if(esl_opt_GetBoolean(go, "--hmm") && esl_opt_GetBoolean(go, "--p7ibv")) {
    if(esl_opt_GetBoolean(go, "--hmmvit")) {
      puts("\nERROR: --hmmvit incompatible with --p7ibv (pins-to-trace not implemented yet)\n");
      goto ERROR;
    }
    if(esl_opt_GetBoolean(go, "--hmmnoband")) {
      puts("\nERROR: --hmmnoband incompatible with --p7ibv (--hmmnoband means no bands)\n");
      goto ERROR;
    }
  }

  /* With --hmm, --cyk is the HMM's Viterbi alignment (--hmmvit) and
   * --nonbanded unbanded optimal accuracy (--hmmnoband); see
   * hmm_map_method_options(). Reject what those can't be combined with
   * (brief 26_0821-192). */
  if(esl_opt_GetBoolean(go, "--hmm") && esl_opt_GetBoolean(go, "--cyk") &&
     (esl_opt_GetBoolean(go, "--hmmnoband") || esl_opt_GetBoolean(go, "--p7ibv") || esl_opt_GetBoolean(go, "--p7kmerchain"))) {
    puts("\nERROR: with --hmm, --cyk means the HMM's Viterbi alignment, which can't be combined with --hmmnoband, --p7ibv or --p7kmerchain\n");
    goto ERROR;
  }
  if(esl_opt_GetBoolean(go, "--hmm") && esl_opt_GetBoolean(go, "--nonbanded") &&
     (esl_opt_GetBoolean(go, "--p7ibv") || esl_opt_GetBoolean(go, "--p7kmerchain"))) {
    puts("\nERROR: with --hmm, --nonbanded means alignment without bands, which can't be combined with --p7ibv or --p7kmerchain\n");
    goto ERROR;
  }

  /* --p7padplus is checked after the CM is read, in p7padplus_errmsg(),
   * since a 0-basepair CM can switch to HMM-only alignment (brief 26_0821-193) */

  /* brief 26_0628-032: --p7kmerchain only derives bands; it needs an
   * anchor mode to use them: --p7band (CM-side) or --hmm (HMM-only banded OA),
   * same requirement as --p7ibv above.
   */
  if(esl_opt_GetBoolean(go, "--p7kmerchain") &&
     (! esl_opt_GetBoolean(go, "--p7band")) && (! esl_opt_GetBoolean(go, "--hmm"))) {
    puts("\nERROR: --p7kmerchain requires --p7band or --hmm\n");
    goto ERROR;
  }
  /* brief 26_0628-038: --p7kmerchain no longer requires --notrunc --
   * do_trunc is now threaded through both the --p7band (brief 26_0628-033) and
   * --hmm (brief 26_0628-038) call sites, mirroring cm_alndata.c's CM-mode dispatch. */
  /* --hmm --p7kmerchain is the k-mer-banded-OA HMM sub-mode;
   * reject the other --hmm sub-modes (Viterbi-trace and unbanded full OA) in
   * combination with it, mirroring the --p7ibv incompatibility above.
   */
  if(esl_opt_GetBoolean(go, "--hmm") && esl_opt_GetBoolean(go, "--p7kmerchain")) {
    if(esl_opt_GetBoolean(go, "--hmmvit")) {
      puts("\nERROR: --hmmvit incompatible with --p7kmerchain (pins-to-trace not implemented yet)\n");
      goto ERROR;
    }
    if(esl_opt_GetBoolean(go, "--hmmnoband")) {
      puts("\nERROR: --hmmnoband incompatible with --p7kmerchain (--hmmnoband means no bands)\n");
      goto ERROR;
    }
  }
  /* brief 26_0628-046: --p7kmerchain-mink only means something if kmerchain
   * is actually in use; not expressible as an esl_getopts "reqs" (a plain
   * "reqs":"--p7kmerchain" would suffice now that the old best-window-anchor
   * deriver is gone, but this
   * manual check is kept for consistency with the mgate/fbvit checks below),
   * mirroring the --p7kmerchain "requires --p7band or --hmm" check above. */
  if(esl_opt_IsOn(go, "--p7kmerchain-mink") && esl_opt_GetInteger(go, "--p7kmerchain-mink") > 0 &&
     (! esl_opt_GetBoolean(go, "--p7kmerchain"))) {
    puts("\nERROR: --p7kmerchain-mink requires --p7kmerchain\n");
    goto ERROR;
  }
  /* brief 26_0628-047: --p7kmerchain-mgate/-fallback-vit only mean something if
   * kmerchain is actually in use; same manual-check shape as
   * --p7kmerchain-mink above. */
  if(esl_opt_IsOn(go, "--p7kmerchain-mgate") && esl_opt_GetInteger(go, "--p7kmerchain-mgate") > 0 &&
     (! esl_opt_GetBoolean(go, "--p7kmerchain"))) {
    puts("\nERROR: --p7kmerchain-mgate requires --p7kmerchain\n");
    goto ERROR;
  }
  if(esl_opt_GetBoolean(go, "--p7kmerchain-fbvit") &&
     (! esl_opt_GetBoolean(go, "--p7kmerchain"))) {
    puts("\nERROR: --p7kmerchain-fbvit requires --p7kmerchain\n");
    goto ERROR;
  }

  *ret_go     = go;
  *ret_infmt  = infmt;
  *ret_outfmt = outfmt;

  return;
  
 ERROR:  // all errors handled here are user errors, so be polite.
  esl_usage(stderr, argv[0], usage);   // use argv[0] because this is about invocation, not version
  esl_fprintf(stderr, "\nwhere basic options are:\n");
  esl_opt_DisplayHelp(stderr, go, 1, 2, 100);     // 1= group; 2 = indentation; 100=textwidth
  esl_fprintf(stderr, "\nTo see more help on available options, do %s -h\n\n", argv[0]);
  exit(1);
}

/* output_header(): 
 *
 * In contrast with other Infernal applications, which output header
 * to stdout, we output the header to stdout only if the user has
 * specified a non-stdout output file for the alignment. Otherwise,
 * the alignment will be printed to stdout without a header because
 * we want it to be a valid Stockholm format (or other) alignment.
 */

static int
output_header(FILE *ofp, const ESL_GETOPTS *go, char *cmfile, char *sqfile, CM_t *cm, int ncpus)
{
  cm_banner(ofp, go->argv[0], banner);
                                            fprintf(ofp, "# CM file:                                     %s\n", cmfile);
			                    fprintf(ofp, "# sequence file:                               %s\n", sqfile);
                                            fprintf(ofp, "# CM name:                                     %s\n", cm->name);
  if (esl_opt_IsUsed(go, "-o"))          {  fprintf(ofp, "# saving alignment to file:                    %s\n", esl_opt_GetString(go, "-o")); }
  if (use_glocal_config(go))             {  fprintf(ofp, "# model configuration:                         global\n"); }

  if (esl_opt_IsUsed(go, "--optacc"))    {  fprintf(ofp, "# alignment algorithm:                         optimal accuracy\n"); }
  if (esl_opt_IsUsed(go, "--cyk"))       {  fprintf(ofp, "# alignment algorithm:                         CYK\n"); }
  if (esl_opt_IsUsed(go, "--sample"))    {  fprintf(ofp, "# sampling aln from posterior distribution:    yes\n"); }
  if (esl_opt_IsUsed(go, "--seed"))      {
    if (esl_opt_GetInteger(go, "--seed") == 0) fprintf(ofp, "# random number seed:                          one-time arbitrary\n");
    else                                       fprintf(ofp, "# random number seed set to:                   %d\n", esl_opt_GetInteger(go, "--seed"));
  }
  if (esl_opt_IsUsed(go, "--notrunc"))   {  fprintf(ofp, "# truncated sequence alignment mode:           off\n"); }
  if (esl_opt_IsUsed(go, "--trbonus"))   {  fprintf(ofp, "# full-length bonus in truncated alignment:    %g bits%s\n", esl_opt_GetReal(go, "--trbonus"),
                                                    esl_opt_GetBoolean(go, "--hmm") ? " [no effect: HMM-only alignment]" : ""); }
  if (esl_opt_IsUsed(go, "--hmm"))       {  fprintf(ofp, "# alignment method:                            p7 HMM only (no CM)%s\n",
                                                    hmm_autoswitched ? " [auto-selected for a 0-basepair CM; --nohmm to use the CM]" : ""); }
  if (hmm_kept_cm_opt != NULL)           {  fprintf(ofp, "# alignment method:                            CM [%s given; the default for a 0-basepair CM is its HMM]\n", hmm_kept_cm_opt); }
  if (esl_opt_IsUsed(go, "--hmmvit"))    {  fprintf(ofp, "# HMM alignment algorithm:                     Viterbi%s\n", hmm_mapped_cyk ? " [--cyk]" : ""); }
  if (esl_opt_IsUsed(go, "--hmmnoband")) {  fprintf(ofp, "# HMM alignment banding:                       off (full OA)%s\n", hmm_mapped_nonbanded ? " [--nonbanded]" : ""); }

  /* Which p7 band builder this run uses, whenever p7 bands are in play:
   * HMM-only mode (--hmm, explicit or auto-selected) or --p7band. Mirrors
   * the deriver dispatch in hmm_alignment() and cm_alndata.c. The --hmm
   * path always runs IBV's divide-and-conquer deriver; --p7band only with
   * --p7ibv-mem. Per-sequence fallbacks (e.g. a k-mer chain finding no
   * anchor) are not reported here. (brief 26_0821-135) The last case,
   * Viterbi-trace bands, is --p7band's default only: HMM-only alignment
   * always has one of the cases before it (brief 26_0821-200). */
  if (esl_opt_GetBoolean(go, "--hmm") || esl_opt_GetBoolean(go, "--p7band")) {
    int  in_hmm = esl_opt_GetBoolean(go, "--hmm");
    char bdesc[256];
    if      (in_hmm && esl_opt_GetBoolean(go, "--hmmnoband")) snprintf(bdesc, sizeof(bdesc), "none [--hmmnoband]");
    else if (in_hmm && esl_opt_GetBoolean(go, "--hmmvit"))    snprintf(bdesc, sizeof(bdesc), "none [--hmmvit: p7 Viterbi trace only]");
    else if (esl_opt_GetBoolean(go, "--p7ibv")) {
      int do_dnc = (in_hmm || esl_opt_GetBoolean(go, "--p7ibv-mem")) ? TRUE : FALSE;
      snprintf(bdesc, sizeof(bdesc), "IBV (Forward/Backward), delta %d milli-bits%s%s%s",
               esl_opt_GetInteger(go, "--p7ibv-delta"),
               do_dnc ? ", divide-and-conquer [-mem]" : "",
               esl_opt_IsUsed(go, "--p7ibv-mode") ? ", mode " : "",
               esl_opt_IsUsed(go, "--p7ibv-mode") ? esl_opt_GetString(go, "--p7ibv-mode") : "");
    }
    else if (esl_opt_GetBoolean(go, "--p7kmerchain"))  snprintf(bdesc, sizeof(bdesc), "kmerchain (k-mer seed and chain)%s%s",
                                                                esl_opt_GetBoolean(go, "--p7kmerchain-ramp") ? ", ramp" : "",
                                                                (! kmerchain_autoselected) ? "" :
                                                                (in_hmm ? " [auto-selected for CLEN > 4000; --hmm --p7ibv for IBV bands]" :
                                                                          " [auto-selected for CLEN > 4000; --hbanded for CP9 HMM bands]"));
    else if (esl_opt_GetBoolean(go, "--p7cp9env"))     snprintf(bdesc, sizeof(bdesc), "CP9 envelope, delta %d milli-bits%s",
                                                                esl_opt_GetInteger(go, "--p7cp9env-delta"),
                                                                cp9env_autoselected ? " [auto-selected for CLEN 1000-4000; --hbanded for CP9 HMM bands]" : "");
    else                                               snprintf(bdesc, sizeof(bdesc), "p7 Viterbi trace (default)");
    fprintf(ofp, "# p7 band method:                              %s\n", bdesc);
  }

  if (esl_opt_IsUsed(go, "--mxsize"))    {
    /* brief 26_0430-305: --mxsize bounds a SINGLE DP matrix, but every worker
     * is handed the full, undivided value -- see the `info[k].mxsize = ...`
     * assignment in serial_master() and the `winfo[k].mxsize = ...` one in
     * hmm_alignment(), neither of which divides by the worker count. So the
     * real worst-case footprint is (multiplier x --mxsize), not --mxsize.
     *
     * (Deliberately no line numbers below: an earlier version of this comment
     * carried six, and D17's extern hoist invalidated all six within a day.
     * Symbols survive hoists; line numbers do not.)
     *
     * The multiplier is NOT always 'ncpus' as passed to this function:
     *  - non-MPI: serial_master()'s `infocnt = (ncpus == 0) ? 1 : ncpus` and
     *    hmm_alignment()'s serial fallback both use ONE concurrent matrix when
     *    ncpus == 0 (--cpu 0, or a build without HMMER_THREADS), not zero.
     *  - MPI: this function is called with (nworkers+1) so the "# MPI: ...
     *    processors" line below counts RANKS correctly -- but mpi_master()
     *    never calls DispatchSqAlignment() nor allocates a P7_GMX; it only
     *    dispatches sequences and collects CM_ALNDATA. The master therefore
     *    allocates NO alignment DP matrix, and only the nworkers running
     *    mpi_worker() (one WORKER_INFO apiece) do.
     *
     * brief 26_0821-199: the multiplier only decides whether to qualify this
     * line as "(per thread)" below -- the "maximum aggregate DP matrix size"
     * line that used to print (multiplier x --mxsize) as a memory figure is
     * removed (brief 26_0821-196/197/199): it left out the model, each
     * worker's own copy of the model, and the stored alignments, and
     * undercounted a worker that can hold up to 2 x --mxsize of matrices at
     * once. See --mxsize in the man page for what else memory use includes. */
    int mxsize_mult;
#ifdef HAVE_MPI
    if (esl_opt_IsUsed(go, "--mpi")) mxsize_mult = ESL_MAX(ncpus - 1, 1);
    else
#endif
      mxsize_mult = ESL_MAX(ncpus, 1);

    if (mxsize_mult > 1) {
      /* Only qualify the limit as per-thread when more than one matrix can
       * exist at once. At mxsize_mult == 1 there is nothing to distinguish it
       * from, and "(per thread)" would contradict the "# number of worker
       * threads: 0" that :3606 prints under --cpu 0 (where the single matrix
       * is allocated in the master, not in a worker). The unqualified form
       * also matches cmsearch.c:2325 / cmscan.c:2616 for the same option. */
      fprintf(ofp, "# maximum DP matrix size (per thread):         %.2f Mb\n", esl_opt_GetReal(go, "--mxsize"));
    }
    else {
      fprintf(ofp, "# maximum DP matrix size:                      %.2f Mb\n", esl_opt_GetReal(go, "--mxsize"));
    }
  }
  if (esl_opt_IsUsed(go, "--hbanded"))   {  fprintf(ofp, "# using HMM bands for acceleration:            yes\n"); }
  if (esl_opt_IsUsed(go, "--tau"))       {  fprintf(ofp, "# tail loss probability for HMM bands set to:  %g\n", esl_opt_GetReal(go, "--tau")); }
  if (esl_opt_IsUsed(go, "--fixedtau"))  {  fprintf(ofp, "# tighten HMM bands when necessary:            no\n"); }
  if (esl_opt_IsUsed(go, "--maxtau"))    {  fprintf(ofp, "# maximum tau allowed during band tightening:  %g\n", esl_opt_GetReal(go, "--maxtau")); }
  if (esl_opt_IsUsed(go, "--nonbanded")) {  fprintf(ofp, "# using HMM bands for acceleration:            no\n"); }
  if (esl_opt_IsUsed(go, "--small"))     {  fprintf(ofp, "# small memory D&C alignment algorithm:        on\n"); }
  if (esl_opt_IsUsed(go, "--no-mxesc"))  {  fprintf(ofp, "# --mxsize engine auto-escalation:             off\n"); }
  if (esl_opt_IsUsed(go, "--no-mxesc-fixedtau")) { fprintf(ofp, "# mxesc fixed-tau (no p7-band ratchet):        off (ratchet restored)\n"); }
  if (esl_opt_IsUsed(go, "--p7cp9env-taucap"))   { fprintf(ofp, "# soft cap on tau tightening:                  %g%s\n", esl_opt_GetReal(go, "--p7cp9env-taucap"),
                                                           esl_opt_GetReal(go, "--p7cp9env-taucap") > 0. ? "" : " (none)"); }
  if (esl_opt_IsUsed(go, "--ckpt-cykbands"))  { fprintf(ofp, "# mxesc Phase2 item2 --ckpt-tier CYK-band tightening: on\n"); }

  if (esl_opt_IsUsed(go, "--sfile"))     {  fprintf(ofp, "# saving alignment score info to file:         %s\n", esl_opt_GetString(go, "--sfile")); }
  if (esl_opt_IsUsed(go, "--tfile"))     {  fprintf(ofp, "# saving parsetrees to file:                   %s\n", esl_opt_GetString(go, "--tfile")); }
  if (esl_opt_IsUsed(go, "--ifile"))     {  fprintf(ofp, "# saving insert information to file:           %s\n", esl_opt_GetString(go, "--ifile")); }
  if (esl_opt_IsUsed(go, "--elfile"))    {  fprintf(ofp, "# saving local end information to file:        %s\n", esl_opt_GetString(go, "--elfile")); }

  if (esl_opt_IsUsed(go, "--mapali"))    {  fprintf(ofp, "# including alignment from file:               %s\n", esl_opt_GetString(go, "--mapali")); }
  if (esl_opt_IsUsed(go, "--mapstr"))    {  fprintf(ofp, "# including structure from alnment from file:  %s\n", esl_opt_GetString(go, "--mapali")); }
  if (esl_opt_IsUsed(go, "--informat"))  {  fprintf(ofp, "# input sequence file format specified as:     %s\n", esl_opt_GetString(go, "--informat")); }
  if (esl_opt_IsUsed(go, "--outformat")) {  fprintf(ofp, "# output alignment format specified as:        %s\n", esl_opt_GetString(go, "--outformat")); }
  if (esl_opt_IsUsed(go, "--dnaout"))    {  fprintf(ofp, "# output alignment alphabet:                   DNA\n"); }
  if (esl_opt_IsUsed(go, "--noprob"))    {  fprintf(ofp, "# posterior probability annotation:            off\n"); }
  if (esl_opt_IsUsed(go, "--matchonly")) {  fprintf(ofp, "# include alignment insert columns:            no\n"); }
  if (esl_opt_IsUsed(go, "--ileaved"))   {  fprintf(ofp, "# forcing interleaved Stockholm output aln:    yes\n"); }
  if (esl_opt_IsUsed(go, "--regress"))   {  fprintf(ofp, "# saving alignment without author info to:     %s\n", esl_opt_GetString(go, "--regress")); }

  /* output number of processors being used, always (this differs from H3 which only does this if --cpu) */
  int output_ncpu = FALSE;
#ifdef HAVE_MPI
  if (esl_opt_IsUsed(go, "--mpi"))       {  fprintf(ofp, "# MPI:                                         on [%d processors]\n", ncpus); output_ncpu = TRUE; }
#endif 
#ifdef HMMER_THREADS
  if (! output_ncpu)                     {  fprintf(ofp, "# number of worker threads:                    %d%s\n", ncpus, (esl_opt_IsUsed(go, "--cpu") ? " [--cpu]" : "")); output_ncpu = TRUE; }
#endif 
  if (! output_ncpu)                     {  fprintf(ofp, "# number of worker threads:                    0 [serial mode; threading unavailable]\n"); }
  fprintf(ofp, "# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -\n");

  return eslOK;
}

/* init_master_cfg()
 * Called by masters, mpi or serial.
 *
 * Errors in the MPI master here are considered to be "recoverable",
 * in the sense that we'll try to delay output of the error message
 * until we've cleanly shut down the worker processes. Therefore
 * errors return (code, errbuf) by the ESL_FAIL mech.
 */
static int
init_master_cfg(const ESL_GETOPTS *go, struct cfg_s *cfg, char *errbuf)
{
  int status;
  
  /* initialize cfg variables used by masters and workers */
  if((status = init_shared_cfg(go, cfg, errbuf)) != eslOK) return status;

  /* open output files */
  cfg->ofp = stdout;
  if (esl_opt_IsUsed(go, "-o")) { 
    if ((cfg->ofp = fopen(esl_opt_GetString(go, "-o"), "w")) == NULL)      ESL_FAIL(eslFAIL, errbuf, "Failed to open -o output file %s\n", esl_opt_GetString(go, "-o"));
  } 
  if (esl_opt_IsUsed(go, "--tfile")) { 
    if ((cfg->tfp = fopen(esl_opt_GetString(go, "--tfile"), "w")) == NULL) ESL_FAIL(eslFAIL, errbuf, "Failed to open --tfile output file %s\n", esl_opt_GetString(go, "--tfile"));
  }
  if (esl_opt_IsUsed(go, "--ifile")) { 
    if ((cfg->ifp = fopen(esl_opt_GetString(go, "--ifile"), "w")) == NULL) ESL_FAIL(eslFAIL, errbuf, "Failed to open --ifile output file %s\n", esl_opt_GetString(go, "--ifile"));
    output_info_file_header(cfg->ifp, "Insert information file created by cmalign.", "");
  }
  if (esl_opt_IsUsed(go, "--elfile")) { 
    if ((cfg->efp = fopen(esl_opt_GetString(go, "--elfile"), "w")) == NULL) ESL_FAIL(eslFAIL, errbuf, "Failed to open --elfile output file %s\n", esl_opt_GetString(go, "--elfile"));
    output_info_file_header(cfg->efp, "EL state (local end) insert information file created by cmalign.", "EL ");
  }
  if (esl_opt_IsUsed(go, "--sfile")) { 
    if ((cfg->sfp = fopen(esl_opt_GetString(go, "--sfile"), "w")) == NULL) ESL_FAIL(eslFAIL, errbuf, "Failed to open --sfile output file %s\n", esl_opt_GetString(go, "--sfile"));
  }
  if (esl_opt_IsUsed(go, "--regress")) { 
    if ((cfg->rfp = fopen(esl_opt_GetString(go, "--regress"), "w")) == NULL) ESL_FAIL(eslFAIL, errbuf, "Failed to open --regress output file %s\n", esl_opt_GetString(go, "--regress"));
  }
  return eslOK;
}

/* init_shared_cfg()
 * Called by serial masters and mpi workers and masters.
 *
 * Errors in the MPI master here are considered to be "recoverable",
 * in the sense that we'll try to delay output of the error message
 * until we've cleanly shut down the worker processes. Therefore
 * errors return (code, errbuf) by the ESL_FAIL mech.
 */
static int
init_shared_cfg(const ESL_GETOPTS *go, struct cfg_s *cfg, char *errbuf)
{
  int status;

  /* open CM file */
  status = cm_file_Open(cfg->cmfile, NULL, FALSE, &(cfg->cmfp), errbuf);
  if      (status == eslENOTFOUND) return status;
  else if (status == eslEFORMAT)   return status;
  else if (status != eslOK)        return status;

  /* open sequence file */
  status = esl_sqfile_Open(cfg->sqfile, cfg->infmt, p7_SEQDBENV, &(cfg->sqfp));
  if      (status == eslENOTFOUND) ESL_FAIL(status, errbuf, "Failed to open sequence file %s for reading\n",          cfg->sqfile);
  else if (status == eslEFORMAT)   ESL_FAIL(status, errbuf, "Sequence file %s is empty or misformatted\n",            cfg->sqfile);
  else if (status == eslEINVAL && cfg->infmt == eslSQFILE_UNKNOWN) ESL_FAIL(status, errbuf, "Can't autodetect format of a stdin or .gz seqfile");
  else if (status != eslOK)        ESL_FAIL(status, errbuf, "Unexpected error %d opening sequence file %s\n", status, cfg->sqfile);  

  cfg->be_verbose = esl_opt_GetBoolean(go, "--verbose");

  return eslOK;
}

/* initialize_cm()
 * Setup the CM based on the command-line options/defaults;
 * set flags and a few parameters. cm_Configure configures
 * the CM.
 */
static int
initialize_cm(const ESL_GETOPTS *go, struct cfg_s *cfg, char *errbuf, CM_t *cm)
{
  int status;

  /* set up alignment options in cm->align_opts */
  if     (  esl_opt_GetBoolean(go, "--cyk"))    cm->align_opts |= CM_ALIGN_CYK;
  else if(  esl_opt_GetBoolean(go, "--sample")) cm->align_opts |= CM_ALIGN_SAMPLE;
  else                                          cm->align_opts |= CM_ALIGN_OPTACC;
  if(  esl_opt_GetBoolean(go, "--hbanded"))     cm->align_opts |= CM_ALIGN_HBANDED;
  if(  esl_opt_GetBoolean(go, "--nonbanded"))   cm->align_opts |= CM_ALIGN_NONBANDED;
  if(  esl_opt_GetBoolean(go, "--p7band"))    { cm->align_opts |= CM_ALIGN_HBANDED; cm->align_opts |= CM_ALIGN_P7BANDED; }
  if(! esl_opt_GetBoolean(go, "--noprob"))      cm->align_opts |= CM_ALIGN_POST;
  if(! esl_opt_GetBoolean(go, "--notrunc"))     cm->align_opts |= CM_ALIGN_TRUNC;
  if(  esl_opt_GetBoolean(go, "--small"))       cm->align_opts |= CM_ALIGN_SMALL; /* --small requires --noprob --nonbanded --cyk */
  if(  esl_opt_GetBoolean(go, "--hmm"))         cm->align_opts |= CM_ALIGN_P7HMM;
  if(  esl_opt_GetBoolean(go, "--hmmvit"))       cm->align_opts |= CM_ALIGN_P7HMMVIT;
  if(  esl_opt_GetBoolean(go, "--hmmnoband"))    cm->align_opts |= CM_ALIGN_P7HMMNOBAND;
  if(  esl_opt_GetBoolean(go, "--ckpt"))        cm->align_opts |= CM_ALIGN_CHECKPT; /* --ckpt: sqrt(M)-mem optacc in local (default) or global (-g), truncated (default) or --notrunc modes */
  /* brief 26_0430-269: --mxsize auto-escalation is ON by default; --no-mxesc opts
   * out (restore pre-269 error-on-overflow behavior). Only the HB free-OptAcc path
   * acts on it (DispatchSqAlignment() gates out --ckpt/--small/--nonbanded/--sample). */
  if(! esl_opt_GetBoolean(go, "--no-mxesc")) cm->align_opts |= CM_ALIGN_MXESC;
  /* brief 26_0430-271 item 1: fixed-tau is now the DEFAULT inside the mxesc
   * framework path; --no-mxesc-fixedtau restores the p7-banded CP9 F/B
   * tau/thresh ratchet.  Measured (26_0430-271, full rmark4h+4e = 1441
   * families + a 5-virus genome panel): zero accuracy movement at Rfam scale
   * (0/1441 families escalate at the default --mxsize, so the path is never
   * reached there), and at true genome scale a 2.0-5.9x wall reduction,
   * 10-15% lower peak RSS, and consistently POSITIVE bit-score deltas.
   *
   * INDEPENDENTLY CONFIRMED by brief 26_0430-275 on an 18-sequence / 5-model
   * panel whose accessions do not overlap 271's: wall and RSS both reproduced
   * (ratchet-restored control 1.41-2.28x slower, 10.4-13.9% more RSS), every
   * bit-score delta >= 0, Rfam output byte-identical.
   *
   * ** AND THE EFFECT IS A CATEGORY LARGER THAN 271 REPORTED.  On 3 of 5
   * independent MPXV genomes the ratchet-restored control produces a
   * CATASTROPHICALLY COLLAPSED alignment -- cm span drops to ~4800 of ~197209
   * columns (2.4% of the model) with a strongly negative bit score, where
   * fixed-tau aligns the full genome correctly.  At MPXV genome scale the
   * ratchet path is not merely slower, it is WRONG.  Do not "restore the old
   * default" without reading 26_0430-275 first. **
   *
   * The condition below deliberately reproduces the option's ORIGINAL
   * incompatibility scope (--ckpt/--small/--nonbanded/--sample/--cyk).  Those
   * engines bypass mxesc entirely and fixed-tau was never measured under them,
   * so default-ON must NOT silently extend into them. */
  if(! esl_opt_GetBoolean(go, "--no-mxesc-fixedtau") &&
     ! esl_opt_GetBoolean(go, "--no-mxesc")          &&
     ! esl_opt_GetBoolean(go, "--ckpt")              &&
     ! esl_opt_GetBoolean(go, "--small")             &&
     ! esl_opt_GetBoolean(go, "--nonbanded")         &&
     ! esl_opt_GetBoolean(go, "--sample")            &&
     ! esl_opt_GetBoolean(go, "--cyk"))
    cm->align_opts |= CM_ALIGN_MXESC_FIXEDTAU;
  /* brief 26_0430-271 item 2: still default OFF (weak/inconsistent benefit). */
  if(  esl_opt_GetBoolean(go, "--ckpt-cykbands"))  cm->align_opts |= CM_ALIGN_CKPT_CYKBANDS;
  /* brief 26_0821-035: test the FLAG, not the option boolean.  This predicate dates
   * from 181af9835 (2012-05-10), when ACCOPTS held only --hbanded/--nonbanded and
   * esl_opt_GetBoolean(go,"--hbanded") was a complete expression of "am I in
   * HMM-banded mode".  --p7band (a4a6af01, 2026-04-30) joined ACCOPTS, and Easel
   * unsets every option toggle-tied to a given one (easel/esl_getopts.c:1332-1338),
   * so --p7band turns --hbanded's BOOLEAN off while :3754 deliberately raises its
   * FLAG -- leaving CM_ALIGN_XTAU unset under --p7band.  Consequences that were
   * never decided: --p7band's two band-derivation fallbacks (cm_alndata.c:1376 and
   * the fp7==NULL path) re-derived with the UNRATCHETED cp9_Seq2Bands() rather than
   * the ratcheted cp9_IterateSeq2Bands() the shipped default uses, and --fixedtau
   * was a silent no-op under --p7band.  Reading cm->align_opts (as every other
   * consumer does, e.g. cm_alndata.c:693-696) fixes both and makes the next
   * acceleration mode added to ACCOPTS inherit the correct behavior.
   *
   * NOTE the interaction, which is NOT resolved by this commit: since
   * brief 26_0430-271 fixed-tau (CM_ALIGN_MXESC_FIXEDTAU) is DEFAULT ON and
   * deliberately suppresses the p7-banded ratchet, but it is consumed in exactly
   * one place (cm_p7_band_chk.c:2047) and does NOT reach cp9_IterateSeq2Bands().
   * So the fallback's ratchet is now ON while the p7 success path's is OFF.
   * Whether the fallback should instead be fixed-tau-aware is Eric's call --
   * see brief 26_0821-035 section A1b.
   */
  if((! esl_opt_GetBoolean(go, "--fixedtau")) &&
     (  cm->align_opts & CM_ALIGN_HBANDED)) { 
    cm->align_opts |= CM_ALIGN_XTAU;
  }

  /* set up configuration options in cm->config_opts */
  if(  esl_opt_GetBoolean(go, "--nonbanded"))   cm->config_opts |= CM_CONFIG_NONBANDEDMX;
  if(! esl_opt_GetBoolean(go, "--notrunc"))     cm->config_opts |= CM_CONFIG_TRUNC;
  if(! use_glocal_config(go)) { /* -g is a no-op in truncation-aware --hmm mode */
    cm->config_opts |= CM_CONFIG_LOCAL;
    cm->config_opts |= CM_CONFIG_HMMLOCAL;
    cm->config_opts |= CM_CONFIG_HMMEL;
  }
  
  cm->tau    = esl_opt_GetReal(go, "--tau");
  cm->maxtau = esl_opt_GetReal(go, "--maxtau");
  cm->trbonus = esl_opt_GetReal(go, "--trbonus"); /* full-length bonus in truncated alignment's mode choice, see cm_tr_FullLengthBonus() */
  /* One p7 band pad for both modes that use p7 bands (brief 26_0821-124).
   * Before, --p7band used --p7padplus (default 7) and --hmm used the CM's
   * built-in p7bpad (10). */
  if(esl_opt_GetBoolean(go, "--p7band") || esl_opt_GetBoolean(go, "--hmm"))
    cm->p7bpad = esl_opt_GetInteger(go, "--p7padplus");
  if(esl_opt_GetBoolean(go, "--p7ibv")) {
    cm->p7_use_ibv   = TRUE;
    cm->p7_ibv_delta = esl_opt_GetInteger(go, "--p7ibv-delta");
    cm->p7_ibv_width = esl_opt_GetInteger(go, "--p7ibv-width");  /* brief 26_0430-140 */
    {                                                            /* brief 26_0430-140: parse --p7ibv-mode */
      const char *ibvmode = esl_opt_GetString(go, "--p7ibv-mode");
      if      (strcmp(ibvmode, "delta")  == 0) cm->p7_ibv_mode = P7IBV_MODE_DELTA;
      else if (strcmp(ibvmode, "fixed")  == 0) cm->p7_ibv_mode = P7IBV_MODE_FIXED;
      else if (strcmp(ibvmode, "hybrid") == 0) cm->p7_ibv_mode = P7IBV_MODE_HYBRID;
      else cm_Fail("--p7ibv-mode must be one of: delta, fixed, hybrid (got '%s')", ibvmode);
    }
    if(esl_opt_GetBoolean(go, "--p7ibv-mem")) {
      cm->p7_ibv_mem       = TRUE;
      cm->p7_ibv_base_slab = esl_opt_GetInteger(go, "--p7ibv-base-slab");
    }
  }
  if(esl_opt_GetBoolean(go, "--p7cp9env")) {   /* brief 26_0821-219 */
    cm->p7_use_cp9env    = TRUE;
    cm->p7_cp9env_delta  = esl_opt_GetInteger(go, "--p7cp9env-delta");
    cm->p7_cp9env_taucap = esl_opt_GetReal(go, "--p7cp9env-taucap");
  }
  if(esl_opt_GetBoolean(go, "--p7kmerchain"))  cm->p7_use_kmerchain  = TRUE;  /* brief 26_0628-027 */
  cm->p7_kmerchain_ramp = esl_opt_GetBoolean(go, "--p7kmerchain-ramp");     /* brief 26_0821-096; default FALSE (flat inter-anchor band) */
  cm->p7_kmerchain_ramp_alpha = esl_opt_GetReal(go, "--p7kmerchain-alpha");  /* brief 26_0628-043; req="--p7kmerchain-ramp" (brief 26_0821-096) so only meaningful there */
  cm->p7_kmerchain_mink = esl_opt_GetInteger(go, "--p7kmerchain-mink");     /* brief 26_0628-046; 0 = disabled (default) */
  cm->p7_kmerchain_mgate = esl_opt_GetInteger(go, "--p7kmerchain-mgate");   /* brief 26_0628-047; 0 = disabled (default) */
  cm->p7_kmerchain_fallback_vit = esl_opt_GetBoolean(go, "--p7kmerchain-fbvit"); /* brief 26_0628-047; default FALSE (--p7ibv fallback) */
  cm->p7_kmerchain_fallback_ibv = esl_opt_GetBoolean(go, "--p7kmerchain-fbibv"); /* brief 26_0430-260; default FALSE (native CP9 fallback) */
  if(esl_opt_GetBoolean(go, "--cykbands")) {
    cm->p7_use_cykbands = TRUE;
    cm->p7_cykbands_pad = esl_opt_GetInteger(go, "--cykpad");
    cm->p7_cykbands_no_dnc = esl_opt_GetBoolean(go, "--no-cykbands-dnc"); /* brief 26_0430-273 */
  }
  if(esl_opt_IsUsed(go, "--dump-bands")) {
    cm->p7_dump_bands_file = (char *) esl_opt_GetString(go, "--dump-bands");
  }

  if((esl_opt_IsUsed(go, "--flanktoins")) && (esl_opt_IsUsed(go, "--flankselfins"))) { 
    configure_root_inserts(cm, esl_opt_GetReal(go, "--flanktoins"), esl_opt_GetReal(go, "--flankselfins"));
  }
  
  /* configure */
  if((status = cm_Configure(cm, errbuf, -1)) != eslOK) return status;

  return eslOK;
}


/* map_alignment()
 *                   
 * Called if the --mapali <f> option is used. Open and read a 
 * MSA from <f>, confirm it was the same alignment used to 
 * build the CM, and convert its aligned sequences to 
 * parsetrees. Return data (sequences and parsetrees) gets 
 * populated into <ret_dataA>.
 * 
 * Also, return the dealigned (cm-> clen length) SS_cons
 * from the alignment in <ret_ss>. This will be used to 
 * overwrite the output alignment's SS_cons if --mapstr 
 * was used. 
 */
static int
map_alignment(const char *msafile, CM_t *cm, int noss_used, char *errbuf, CM_ALNDATA ***ret_dataA, int *ret_ndata, char **ret_ss)
{
  int            status;
  char          *nrmsg     = NULL;  /* cm_msa_CheckNonresidue()'s message */
  ESL_MSAFILE   *afp       = NULL;
  ESL_MSA       *msa       = NULL;
  ESL_ALPHABET  *abc       = (ESL_ALPHABET *) cm->abc; /* removing const'ness to make compiler happy. Safe. */
  uint32_t       chksum    = 0;
  int            i, x;              /* counters */
  int            apos, uapos, cpos; /* counter over aligned, unaligned, consensus positions */
  int           *a2u_map   = NULL;  /* map from aligned to unaligned positions */
  Parsetree_t   *mtr       = NULL;  /* the guide tree for mapali */
  CM_ALNDATA   **dataA     = NULL;  /* includes ptrs to sq and parsetrees */
  char          *aseq      = NULL;  /* aligned sequence, req'd by Transmogrify() */
  char          *ss        = NULL;  /* msa's SS_cons, if there is one, dealigned to length cm->clen */
  int           *used_el   = NULL;  /* [1..msa->alen] used_el[apos] = TRUE if apos is modeled by EL state, else FALSE */
  /* variables used for copying the structure and possibly removing broken basepairs (for which exactly 1 of the 2 paired positions is a consensus column */
  int            opos;              /* position that apos pairs with */
  int           *i_am_rf   = NULL;  /* [1..msa->alen] i_am_rf[apos] = 1 if alignment position apos is a consensus (RF) position, else 0 */
  int           *msa_ct    = NULL;  /* [1..msa->alen] msa_ct[apos] = x; x==0 if apos is unpaired, x==opos if apos is paired to opos in msa->ss_cons */
  char          *msa_ss_cons_copy = NULL; /* copy of the msa's SS_cons we remove broken basepair halves from */
  
  status = esl_msafile_Open(&abc, msafile, NULL, eslMSAFILE_UNKNOWN, NULL, &afp);
  if (status != eslOK) esl_msafile_OpenFailure(afp, status);

  status = esl_msafile_Read(afp, &msa);
  if (status != eslOK) esl_msafile_ReadFailure(afp, status);
  /* fail through errbuf, so that each caller fails its own way (MPI, HMM-only) */
  if (cm_msa_CheckNonresidue(msa, &nrmsg) != eslOK) {
    esl_msa_Destroy(msa);
    esl_msafile_Close(afp);
    snprintf(errbuf, eslERRBUFSIZE, "--mapali: %s", nrmsg);  /* may cut off the end of the row name, see cm_sq_CheckNonresidue() */
    free(nrmsg);
    return eslEFORMAT;
  }

  if (! (cm->flags & CMH_CHKSUM))  cm_Fail("CM has no checksum. --mapali unreliable without it.");
  if (! (cm->flags & CMH_MAP))     cm_Fail("CM has no map. --mapali can't work without it.");
  esl_msa_Checksum(msa, &chksum);
  if (cm->checksum != chksum)      cm_Fail("--mapali MSA %s isn't same as the one CM came from (checksum mismatch)", msafile);

  /* allocate and initialize dataA */
  ESL_ALLOC(dataA, sizeof(CM_ALNDATA *) * msa->nseq);
  for(i = 0; i < msa->nseq; i++) dataA[i] = cm_alndata_Create();

  /* allocated msa_ct */
  ESL_ALLOC(msa_ct, sizeof(int) * (msa->alen+1));

  /* if --noss used, potentially remove ss_cons and replace with no basepairs */
  if(noss_used) { 
    if(msa->ss_cons != NULL) { free(msa->ss_cons); msa->ss_cons = NULL; }
    ESL_ALLOC(msa->ss_cons, sizeof(char) * (msa->alen+1)); msa->ss_cons[msa->alen] = '\0'; 
    memset(msa->ss_cons,  '.', msa->alen);
  }  

  /* get SS_cons from the msa possibly for --mapstr, important to do it here, before it is potentially deknotted in HandModelmaker() */
  if(msa->ss_cons != NULL) { 
    /* post 1.1.1 release modification [EPN, Tue Jul 28 15:34:45 2015] 
     * Be careful to deal with basepairs where exactly one of the two paired positions is a consensus 
     * position (other is an insert). The way we deal is to remove the structure annotation for the 
     * one that is a consensus position. Replace it with a '.'.
     */
    /* set i_am_rf array, i_am_rf[apos] = 1 if apos is a consensus position, else it's 0 */
    ESL_ALLOC(i_am_rf, sizeof(int) * (msa->alen+1));
    esl_vec_ISet(i_am_rf, (msa->alen+1), 0);
    for(cpos = 1; cpos <= cm->clen; cpos++) i_am_rf[cm->map[cpos]] = 1;

    /* get CT array that describes all basepairs in the ss_cons (ct array is 1..alen, not 0..alen-1 */
    if((status = esl_strdup(msa->ss_cons, msa->alen, &msa_ss_cons_copy)) != eslOK) cm_Fail("Out of memory");
    if((status = esl_wuss2ct(msa_ss_cons_copy, msa->alen, msa_ct)) != eslOK) cm_Fail("Problem including structure from --mapali, maybe out of memory");
    for(apos = 1; apos <= msa->alen; apos++) { 
      if(i_am_rf[apos] && msa_ct[apos] != 0) { 
        /* apos is a consensus position that is part of a pair, make
         * sure it's mate is also consensus, if not, remove the
         * annotation of both of them from the consensus structure
         */
        opos = msa_ct[apos];
        if(! i_am_rf[opos]) { 
          msa_ss_cons_copy[apos-1] = '.';
          msa_ss_cons_copy[opos-1] = '.';
        }
      }
    }

    ESL_ALLOC(ss, sizeof(char) * (cm->clen+1));
    ss[cm->clen] = '\0';
    for(cpos = 1; cpos <= cm->clen; cpos++) ss[cpos-1] = msa_ss_cons_copy[cm->map[cpos]-1];
  }
  else { 
    cm_Fail("--mapali MSA in %s does not have any SS_cons annotation, use --noss if you used --noss with cmbuild", msafile);
  }

  /* add RF annotation to the msa, so we can use it in HandModelMaker() */
  if(msa->rf != NULL) free(msa->rf);
  ESL_ALLOC(msa->rf, sizeof(char) * (msa->alen+1));
  /* init to all inserts, then set match states based on cm->map */
  for (apos = 0; apos <  msa->alen; apos++) msa->rf[apos] = '.';
  for (cpos = 1; cpos <= cm->clen;  cpos++) msa->rf[cm->map[cpos]-1] = 'x'; /* note off by one */

  /* create a guide tree, which we'll need to convert aligned sequences to parsetrees */
  status = HandModelmaker(msa, errbuf, 
			  TRUE,  /* use_rf */
			  FALSE, /* use_el, no */
			  FALSE, /* use_wts, irrelevant */
			  0.5,   /* symfrac, irrelevant */
			  NULL,  /* returned CM, irrelevant */
			  &mtr); /* guide tree */
  if(status != eslOK) return status;

  /* create a parsetree from each aligned sequence */
  ESL_ALLOC(used_el, sizeof(int)  * (msa->alen+1));
  used_el[0] = FALSE; /* invalid */
  for(apos = 0; apos < msa->alen; apos++) { 
    used_el[apos+1] = (msa->rf[apos] == '~') ? TRUE : FALSE;
  }
  ESL_ALLOC(a2u_map, sizeof(int)  * (msa->alen+1));
  a2u_map[0] = -1; /* invalid */
  for (i = 0; i < msa->nseq; i++) { 
    if((status = Transmogrify(cm, errbuf, mtr, msa->ax[i], used_el, msa->alen, &(dataA[i]->tr))) != eslOK) return status;
    /* dataA[i]->tr is in alignment coords, convert it to unaligned coords.
     * First we construct a map of aligned to unaligned coords, then
     * we use it to convert. 
     * Only residues get an unaligned coord: gaps *and* missing data
     * ('~', e.g. fragment ends) are removed by esl_sq_FetchFromMSA()
     * below, so counting '~' here would offset every coord after it.
     */
    uapos = 1;
    for(apos = 1; apos <= msa->alen; apos++) { 
      a2u_map[apos] = (esl_abc_XIsResidue(msa->abc, msa->ax[i][apos])) ? uapos++ : -1;
    }
    for(x = 0; x < dataA[i]->tr->n; x++) { 
      if(dataA[i]->tr->emitl[x] != -1) dataA[i]->tr->emitl[x] = a2u_map[dataA[i]->tr->emitl[x]];
      if(dataA[i]->tr->emitr[x] != -1) dataA[i]->tr->emitr[x] = a2u_map[dataA[i]->tr->emitr[x]];
    }
  }

  /* get sequences */
  for (i = 0; i < msa->nseq; i++) esl_sq_FetchFromMSA(msa, i, &(dataA[i]->sq));

  *ret_dataA = dataA;
  *ret_ndata = msa->nseq;
  *ret_ss    = ss;

  esl_msafile_Close(afp);
  esl_msa_Destroy(msa);
  FreeParsetree(mtr);
  free(a2u_map);
  free(used_el);
  if(i_am_rf          != NULL) free(i_am_rf);
  if(msa_ct           != NULL) free(msa_ct);
  if(msa_ss_cons_copy != NULL) free(msa_ss_cons_copy);

  return eslOK;

 ERROR:
  *ret_ndata = 0;
  *ret_dataA = NULL;
  if (dataA     != NULL) { 
    for(i = 0; i < msa->nseq; i++) cm_alndata_Destroy(dataA[i], TRUE); 
    dataA = NULL;
  }
  if (afp             != NULL) esl_msafile_Close(afp);
  if (msa             != NULL) esl_msa_Destroy(msa);
  if (a2u_map         != NULL) free(a2u_map);
  if (aseq            != NULL) free(aseq);  
  if(i_am_rf          != NULL) free(i_am_rf);
  if(msa_ct           != NULL) free(msa_ct);
  if(msa_ss_cons_copy != NULL) free(msa_ss_cons_copy);

  ESL_FAIL(status, errbuf, "out of memory");
}

static int
output_alignment(ESL_GETOPTS *go, struct cfg_s *cfg, char *errbuf, CM_t *cm, FILE *ofp, CM_ALNDATA **dataA, int ndata, char *map_sscons)
{
  int           status;
  ESL_MSA      *msa = NULL;
  int           j;
  ESL_SQ      **sqpA = NULL;   /*  array of sequence pointers,  only nec for Parsetrees2Alignment() */
  Parsetree_t **trA  = NULL;   /*  array of Parsetree pointers, only nec for Parsetrees2Alignment() */
  char        **ppstrA = NULL; /*  array of PP string pointers, only nec for Parsetrees2Alignment() */
  float         sc;
  float         struct_sc;
  int           first_ali = (dataA[0]->idx == 0) ? TRUE : FALSE;
  int           cpos, apos;   /* counters over consensus positions, alignment positions */

  /* contract check */
  if(ofp == cfg->tmpfp && esl_opt_GetBoolean(go, "--ileaved")) ESL_FAIL(eslEINVAL, errbuf, "--ileaved enabled, but trying to output to temporary alignment file. This shouldn't happen.");
  if(ofp == cfg->tmpfp && cfg->outfmt != eslMSAFILE_PFAM && cfg->outfmt != eslMSAFILE_STOCKHOLM) ESL_FAIL(eslEINVAL, errbuf, "output format not Stockholm, nor Pfam, but trying to output to temporary alignment file. This shouldn't happen.");
  if(esl_opt_GetBoolean(go, "--mapstr") && map_sscons == NULL) ESL_FAIL(eslEINVAL, errbuf, "--mapstr enabled, but SS_cons not read from the --mapali alignment.");

  /* output the parsetrees, if nec */
  if(cfg->tfp != NULL) { 
    for (j = 0; j < ndata; j++) { 
      if((status = ParsetreeScore(cm, NULL, errbuf, dataA[j]->tr, dataA[j]->sq->dsq, FALSE, &sc, &struct_sc, NULL, NULL, NULL)) != eslOK) return status;
      fprintf(cfg->tfp, ">%s\n", dataA[j]->sq->name);
      fprintf(cfg->tfp, "  %16s %.2f bits\n", "SCORE:", sc);
      fprintf(cfg->tfp, "  %16s %.2f bits\n", "STRUCTURE SCORE:", struct_sc);
      ParsetreeDump(cfg->tfp, dataA[j]->tr, cm, dataA[j]->sq->dsq);
      fprintf(cfg->tfp, "//\n");
    }
  }

  /* print per-CM info to insertfp and elfp, if nec */
  if(first_ali && cfg->ifp != NULL) { fprintf(cfg->ifp, "%s %d\n", cm->name, cm->clen); } 
  if(first_ali && cfg->efp != NULL) { fprintf(cfg->efp, "%s %d\n", cm->name, cm->clen); } 

  /* create the alignment */
  ESL_ALLOC(sqpA,   sizeof(ESL_SQ *)      * ndata); for(j = 0; j < ndata; j++) sqpA[j]   = dataA[j]->sq;
  ESL_ALLOC(trA,    sizeof(Parsetree_t *) * ndata); for(j = 0; j < ndata; j++) trA[j]    = dataA[j]->tr;
  ESL_ALLOC(ppstrA, sizeof(char *)        * ndata); for(j = 0; j < ndata; j++) ppstrA[j] = dataA[j]->ppstr;
  if((status = Parsetrees2Alignment(cm, errbuf, cfg->abc_out, sqpA, NULL, trA, ppstrA, ndata, cfg->ifp, cfg->efp, 
                                    /*do_full=*/TRUE, 
                                    /*do_matchonly=*/esl_opt_GetBoolean(go, "--matchonly"), 
                                    /*allow_trunc=*/esl_opt_GetBoolean(go, "--miss"), 
                                    &msa)) != eslOK) return status;

  if(ofp == cfg->rfp) { /* --regress file, remove GF author annotation */
    free(msa->au);
    msa->au = NULL;
  }

  /* optional structure-status annotation (#=GR PS, #=GC bp_cons).
   * Off by default -> no Append* calls -> byte-identical output.
   *
   * The per-seq #=GR PS line uses non-blank placeholders (no embedded spaces), so
   * it round-trips the small-memory Pfam regurgitator (esl_msafile2_RegurgitatePfam,
   * which tokenizes #=GR values on whitespace) and is emitted on BOTH the in-memory
   * and the merge (ofp == cfg->tmpfp, i.e. --small or input too large for one block)
   * output paths.
   *
   * The #=GC bp_cons (conservation) and #=GC bp_cov (covariation / mutual
   * information) family lines each span all sequences, so on the merge path they
   * cannot be written per block. Instead each block's per-consensus-pair counts
   * (canonical-fraction counts for bp_cons, a 4x4 joint nt table for bp_cov) are
   * accumulated into the shared cfg->bpcons_acc (created on the first block here);
   * create_and_output_final_msa() encodes and emits the line(s) once all blocks
   * are merged. On the in-memory (single-block) path they are written directly
   * here, as before. --bpcov is independent of --bpcons (either, both, neither). */
  if(esl_opt_GetBoolean(go, "--bpstatus") || esl_opt_GetBoolean(go, "--bpcons") || esl_opt_GetBoolean(go, "--bpcov")) {
    int in_merge_path = (ofp == cfg->tmpfp);
    int do_bpcons     = esl_opt_GetBoolean(go, "--bpcons");
    int do_bpcov      = esl_opt_GetBoolean(go, "--bpcov");
    int do_perseq     = esl_opt_GetBoolean(go, "--bpstatus");
    int do_famcons    = do_bpcons && (! in_merge_path);
    int do_famcov     = do_bpcov  && (! in_merge_path);
    if(do_perseq || do_famcons || do_famcov) {
      if((status = cm_alignment_annotate_status(cm, errbuf, msa, do_perseq, do_famcons, do_famcov)) != eslOK) return status;
    }
    if(in_merge_path && (do_bpcons || do_bpcov)) {
      if(cfg->bpcons_acc == NULL &&
         (status = cm_alignment_bpcons_acc_Create(cm, errbuf, msa, do_bpcov, &(cfg->bpcons_acc))) != eslOK) return status;
      if((status = cm_alignment_bpcons_acc_Add(cm, errbuf, cfg->bpcons_acc, msa)) != eslOK) return status;
    }
  }

  /* rewrite SS_cons if --mapstr used */
  if(esl_opt_GetBoolean(go, "--mapstr")) { 
    /* step along the existing SS_cons, overwriting consensus positions in place */
    cpos = 0; /* span 0..clen-1 */
    for(apos = 0; apos < msa->alen; apos++) { /* span 0..alen-1 */
      if((! esl_abc_CIsGap    (cm->abc, msa->rf[apos])) && 
	 (! esl_abc_CIsMissing(cm->abc, msa->rf[apos]))) { 
	msa->ss_cons[apos] = map_sscons[cpos++];    
      }
    }
  }

  /* Determine format: if we're printing to a tmpfile we must use
   * Pfam format, so we can go back later and merge all alignments
   * in the tmpfile. If we're not printing to a tmpfile, then we
   * are about to output the full alignment in one block, and 
   * we do that in the output format cfg->outfmt. We've checked
   * that this all makes sense earlier in the program, and the
   * contract of this function asserted so (see above).
   */
  status = esl_msafile_Write(ofp, msa, (ofp == cfg->tmpfp ? eslMSAFILE_PFAM : cfg->outfmt));
  if      (status == eslEMEM) ESL_FAIL(status, errbuf, "Memory error when outputting alignment\n");
  else if (status != eslOK)   ESL_FAIL(status, errbuf, "Writing alignment file failed with error %d\n", status);

  if(msa    != NULL) esl_msa_Destroy(msa);
  if(sqpA   != NULL) free(sqpA);
  if(trA    != NULL) free(trA);
  if(ppstrA != NULL) free(ppstrA);

  return eslOK;

 ERROR:
  if(msa    != NULL) esl_msa_Destroy(msa);
  if(sqpA   != NULL) free(sqpA);
  if(trA    != NULL) free(trA);
  if(ppstrA != NULL) free(ppstrA);
  return status;
}


/* Function: output_info_file_header
 * Date:     EPN, Fri Dec  4 08:15:31 2009
 *
 * Purpose:  Print the header section of an insert or EL insert
 *           (--ifile, --elfile) information file.
 *
 * Returns:  void
 */
void
output_info_file_header(FILE *fp, char *firstline, char *elstring)
{
  fprintf(fp, "# %s\n", firstline);
  fprintf(fp, "# This file includes 2+<nseq> non-'#' pre-fixed lines per model used for alignment,\n");
  fprintf(fp, "# where <nseq> is the number of sequences in the target file.\n");
  fprintf(fp, "# The first non-'#' prefixed line per model includes 2 tokens, separated by a single space (' '):\n");
  fprintf(fp, "# The first token is the model name and the second is the consensus length of the model (<clen>).\n");
  fprintf(fp, "# The following <nseq> lines include (4+3*<n>) whitespace delimited tokens per line.\n");
  fprintf(fp, "# The format for these <nseq> lines is:\n");
  fprintf(fp, "#   <seqname> <seqlen> <spos> <epos> <c_1> <u_1> <i_1> <c_2> <u_2> <i_2> .... <c_x> <u_x> <i_x> .... <c_n> <u_n> <i_n>\n");
  fprintf(fp, "#   indicating <seqname> has >= 1 %sinserted residues after <n> different consensus positions,\n", elstring);
  fprintf(fp, "#   <seqname> is the name of the sequence\n");
  fprintf(fp, "#   <seqlen>  is the unaligned length of the sequence\n");
  fprintf(fp, "#   <spos>    is the first (5'-most) consensus position filled by a nongap for this sequence (-1 if 0 nongap consensus posns)\n");
  fprintf(fp, "#   <epos>    is the final (3'-most) consensus position filled by a nongap for this sequence (-1 if 0 nongap consensus posns)\n");
  fprintf(fp, "#   <c_x> is a consensus position (between 0 and <clen>; if 0: inserts before 1st consensus posn)\n");
  fprintf(fp, "#   <u_x> is the *unaligned* position (b/t 1 and <seqlen>) in <seqname> of the first %sinserted residue after <c_x>.\n", elstring);
  fprintf(fp, "#   <i_x> is the number of %sinserted residues after position <c_x> for <seqname>.\n", elstring);
  fprintf(fp, "# Lines for sequences with 0 %sinserted residues will include only <seqname> <seqlen> <spos> <epos>.\n", elstring);
  fprintf(fp, "# The final non-'#' prefixed line per model includes only '//', indicating the end of info for a model.\n");
  fprintf(fp, "#\n");

  return;
}

/* Function: output_scores()
 * Date:     EPN, Tue Jan  3 14:49:56 2012
 *
 * Purpose:  Print scores and other information to a scores file.
 *
 * Returns:  eslOK on success.
 *           eslEMEM if out of memory.
 */
int
output_scores(FILE *ofp, CM_t *cm, char *errbuf, CM_ALNDATA **dataA, int ndata, int first_idx, int be_verbose)
{
  int   status;               /* easel status */
  int   i;                    /* counter */
  int   namewidth = 8;        /* length of 'seq name' */
  char *namedashes = NULL;    /* namewidth-long string of dashes */
  int   idxwidth;    ;        /* length of max index */
  char *idxdashes = NULL;     /* idxwidth-long string of dashes */
  int64_t maxidx;             /* maximum index */
  
  /* alignment options */
  int do_nonbanded = (cm->align_opts & CM_ALIGN_NONBANDED) ? TRUE : FALSE;
  int do_post      = (cm->align_opts & CM_ALIGN_POST)      ? TRUE : FALSE;
  int do_trunc     = (cm->align_opts & CM_ALIGN_TRUNC)     ? TRUE  : FALSE;

  for(i = first_idx; i < ndata; i++) namewidth = ESL_MAX(namewidth, strlen(dataA[i]->sq->name));

  maxidx = dataA[ndata-1]->idx+1;
  idxwidth = 0; do { idxwidth++; maxidx/=10; } while (maxidx); /* poor man's (int)log_10(maxidx)+1 */
  idxwidth = ESL_MAX(idxwidth, 3);

  ESL_ALLOC(namedashes, sizeof(char) * (namewidth+1));
  namedashes[namewidth] = '\0';
  for(i = 0; i < namewidth; i++) namedashes[i] = '-';

  ESL_ALLOC(idxdashes, sizeof(char) * (idxwidth+1));
  idxdashes[idxwidth] = '\0';
  for(i = 0; i < idxwidth; i++) idxdashes[i] = '-';

  fprintf(ofp, "# %*s  %-*s  %6s  %7s  %7s  %5s  %8s  %6s  %-30s  %8s",    idxwidth, "",          namewidth,         "",      " ",        "",        "",      "",         "",       "", "       running time (s)",         "");
  if(be_verbose) fprintf(ofp, "  %7s  %7s  %7s  %11s  %9s", "", "", "", "", "");
  fprintf(ofp, "\n");

  fprintf(ofp, "# %*s  %-*s  %6s  %7s  %7s  %5s  %8s  %6s  %30s  %8s",     idxwidth, "",          namewidth,         "",      " ",        "",        "",      "",         "",       "", "-------------------------------", "");
  if(be_verbose) fprintf(ofp, "  %7s  %7s  %7s  %11s  %9s", "", "", "", "", "");
  fprintf(ofp, "\n");

  fprintf(ofp, "# %*s  %-*s  %6s  %7s  %7s  %5s  %8s  %6s  %9s  %9s  %9s  %8s", idxwidth, "idx",   namewidth, "seq name", "length", "cm from",   "cm to", "trunc",   "bit sc", "avg pp", "band calc", "alignment", "total", "mem (Mb)");
  if(be_verbose) fprintf(ofp, "  %7s  %7s  %7s  %11s  %9s", "tau", "thresh1", "thresh2", "method", "bandretry");
  fprintf(ofp, "\n");

  fprintf(ofp, "# %*s  %-*s  %6s  %7s  %7s  %5s  %8s  %6s  %9s  %9s  %9s  %8s", idxwidth, idxdashes, namewidth, namedashes, "------", "-------", "-------", "-----", "--------", "------", "---------", "---------", "---------", "--------");
  if(be_verbose) fprintf(ofp, "  %7s  %7s  %7s  %11s  %9s", "-------", "-------", "-------", "-----------", "---------");
  fprintf(ofp, "\n");

  for(i = first_idx; i < ndata; i++) { 
    fprintf(ofp, "  %*" PRId64 "  %-*s  %6" PRId64 "  %7d  %7d", idxwidth, dataA[i]->idx+1, namewidth, dataA[i]->sq->name, dataA[i]->sq->n, dataA[i]->spos, dataA[i]->epos);
    /* tr == NULL: a --hmm row (see hmm_output_scores()); label it by the
     * model span when truncation was allowed, else "no", as in CM mode */
    if(dataA[i]->tr == NULL && (! do_trunc)) { 
      fprintf(ofp, "  %5s", "no");
    }
    else if(dataA[i]->tr == NULL) { 
      if     (dataA[i]->spos != 1 && dataA[i]->epos != cm->clen) fprintf(ofp, "  %5s", "5'&3'");
      else if(dataA[i]->spos == 1 && dataA[i]->epos != cm->clen) fprintf(ofp, "  %5s", "3'");
      else if(dataA[i]->spos != 1 && dataA[i]->epos == cm->clen) fprintf(ofp, "  %5s", "5'");
      else if(dataA[i]->spos == 1 && dataA[i]->epos == cm->clen) fprintf(ofp, "  %5s", "no");
    }
    else { 
      if     (dataA[i]->tr->mode[0] == TRMODE_T) fprintf(ofp, "  %5s", "5'&3'");
      else if(dataA[i]->tr->mode[0] == TRMODE_L) fprintf(ofp, "  %5s", "3'");
      else if(dataA[i]->tr->mode[0] == TRMODE_R) fprintf(ofp, "  %5s", "5'");
      else                                       fprintf(ofp, "  %5s", "no");
    }
    fprintf(ofp, "  %8.2f", dataA[i]->sc);
    if(do_post && dataA[i]->pp >= 0.) fprintf(ofp, "  %6.3f", dataA[i]->pp); /* pp < 0: none (--hmm --hmmvit) */
    else               fprintf(ofp, "  %6s",   "-");
    if(! do_nonbanded) fprintf(ofp, "  %9.2f", dataA[i]->secs_bands);
    else               fprintf(ofp, "  %9s",   "-");
    fprintf(ofp, "  %9.2f  %9.2f", dataA[i]->secs_aln, dataA[i]->secs_tot);
    fprintf(ofp, "  %8.2f", dataA[i]->mb_peak); /* brief 26_0821-197: was mb_tot, which counted matrices that never ran */
    if(be_verbose) { 
      char retrybuf[CM_BANDRETRY_STRLEN];
      if(dataA[i]->tau > -0.5) fprintf(ofp, "  %7.2g", dataA[i]->tau); /* tau is -1. if aln did not use HMM bands */
      else                     fprintf(ofp, "  %7s", "-");
      if(do_trunc && dataA[i]->tr != NULL) fprintf(ofp, "  %7.3f  %7.3f", dataA[i]->thresh1, dataA[i]->thresh2); 
      else                     fprintf(ofp, "  %7s  %7s", "-", "-");
      fprintf(ofp, "  %11s  %9s", cm_alndata_MethodString(dataA[i]->method), cm_alndata_BandRetryString(dataA[i]->bandretry, retrybuf));
    }
    fprintf(ofp, "\n");
  }

  if(namedashes != NULL) free(namedashes);
  if(idxdashes  != NULL) free(idxdashes);
  return eslOK;

 ERROR: 
  ESL_FAIL(status, errbuf, "out of memory");
  return status; /* NEVER REACHED */
}

/* Function: create_and_output_final_msa
 * Incept:   EPN, Mon Dec 14 05:35:51 2009
 *
 * Purpose:  Read the >=1 MSAs that were written to a temporary file,
 *           merge them and output the merged MSA to a file without
 *           storing any of the full MSAs (incl. the final one) in
 *           memory.  To accomplish this a first pass of reading is
 *           done to determine how many gap columns must be added to
 *           each MSA to create the merged MSA during which only non
 *           per-sequence information is stored. After this pass, with
 *           the size of the merged alignment known, a second pass
 *           occurs during which only GS annotation is regurgitated
 *           (if any exists in at least 1 aln). Then a final pass
 *           occurs during which all other per-sequence data (PPs,
 *           aligned seqs) are regurgitated, taking care to add gap
 *           columns as necessary to make each input alignment the
 *           correct width of the merged alignment.
 *
 * Args:     go      - options
 *           cfg     - cmalign config
 *           errbuf  - for error messages
 *           cm      - CM used for alignment, useful for cm->clen
 *           tmpfile - name of temporary file with alignments to merge
 *           ppcons  - #=GC PP_cons of the merged alignment's consensus
 *                     columns, [0..clen-1], or NULL for no PP_cons line
 *                     (HMM-only alignment writes one; CM mode does not)
 * 
 * Returns:   <eslOK> on success. 
 *            Returns <eslEOF> if there are no more alignments in <afp>.
 *            <eslEFORMAT> if parse fails because of a file format problem,
 *            in which case afp->errbuf is set to contain a formatted message 
 *            that indicates the cause of the problem. <eslEMEM> on allocation
 *            error.
 *
 * Xref:      /groups/eddy/home/nawrockie/notebook/9_1211_inf_cmalign_memeff/
 */
int 
create_and_output_final_msa(const ESL_GETOPTS *go, const struct cfg_s *cfg, char *errbuf, CM_t *cm, int nali, char *tmpfile, const char *ppcons) 
{
  int           status;
  int           ai;                            /* counters over alignments */
  int           nseq_tot;                      /* number of sequences in all alignments */
  int           nseq_cur;                      /* number of sequences in current alignment */
  int64_t       alen_cur;                      /* length of current alignment */
  int64_t      *alenA = NULL;                  /* [0..nali_tot-1] alignment length of input msas (even after 
						* potentially removingeinserts (--rfonly)) */
  ESL_MSA     **msaA = NULL;                   /* [0..nali_tot-1] all msas read from all files */
  int          *maxins = NULL;                 /* [0..cpos..cm->clen+1] max number of inserts 
						* before each consensus position in all alignments */
  int          *maxel = NULL;                  /* [0..cpos..cm->clen+1] max number of EL inserts ('~' missing data symbols) 
						* before each consensus position in all alignments */
  int           cur_clen;                      /* consensus length (non-gap #=GC RF length) of current alignment */
  int           apos;                          /* alignment position */
  ESL_MSA      *fmsa = NULL;                   /* the merged alignment created by merging all alignments in msaA */
  /*int           alen_fmsa;*/                  /* number of columns in merged MSA */
  int          *ngap_insA = NULL;               /* [0..alen] number of insert gap columns to add after each alignment column when merging */
  int          *ngap_elA = NULL;                /* [0..alen] number of missing data ('~') gap columns to add after each alignment column when merging */
  int          *ngap_eitherA = NULL;            /* [0..apos..alen] = ngap_insA[apos] + ngap_elA[apos] */
  char         *rf2print = NULL;                /* #=GC RF annotation for final alignment */
  char         *ss_cons2print = NULL;           /* #=GC SS_cons annotation for final alignment */
  char         *bpcons2print = NULL;            /* #=GC bp_cons annotation for final alignment (--bpcons merge path only) */
  char         *bpcov2print  = NULL;            /* #=GC bp_cov  annotation for final alignment (--bpcov  merge path only) */
  char         *ppcons2print = NULL;            /* #=GC PP_cons annotation for final alignment (HMM-only alignment only) */

  /* variables only used in small mode */
  int           ngs_cur;                       /* number of GS lines in current alignment (only used if do_small) */
  int           gs_exists = FALSE;             /* set to TRUE if do_small and any input aln has >= 1 GS line */
  int           maxname, maxgf, maxgc, maxgr;  /* max length of seqname, GF tag, GC tag, GR tag in all input alignments */
  int           maxname_cur, maxgf_cur, maxgc_cur, maxgr_cur; /* max length of seqname, GF tag, GC tag, GR tag in current input alignment */
  int           margin = 0;                    /* total margin length for output msa */
  int           regurg_header = FALSE;         /* set to TRUE if we're printing out header */
  int           regurg_gf     = FALSE;         /* set to TRUE if we're printing out GF */
  ESL_MSAFILE2 *afp;

  /* Allocate and initialize */
  ESL_ALLOC(msaA,   sizeof(ESL_MSA *) * nali);
  ESL_ALLOC(alenA,  sizeof(int64_t) * nali);

  /****************************************************************************
   * Read alignments one at a time, storing all non-sequence info, separately *
   ****************************************************************************/
  if((status = esl_msafile2_Open(tmpfile, NULL, &afp)) != eslOK) cm_Fail("unable to open temp file %s for reading", tmpfile);

  ai = 0;
  nseq_tot = 0;
  maxname = maxgf = maxgc = maxgr = 0;

  /* allocate maxins */
  ESL_ALLOC(maxins, sizeof(int) * (cm->clen+1)); 
  esl_vec_ISet(maxins, (cm->clen+1), 0);
  /* allocate maxel */
  ESL_ALLOC(maxel, sizeof(int) * (cm->clen+1)); 
  esl_vec_ISet(maxel, (cm->clen+1), 0); /* these will all stay 0 unless we see '~' in the alignments */

  /* read all alignments, there should be nali of them */
  for(ai = 0; ai < nali; ai++) { 
    status = esl_msafile2_ReadInfoPfam(afp, NULL, cfg->abc, -1, NULL, NULL, &(msaA[ai]), &nseq_cur, &alen_cur, &ngs_cur, &maxname_cur, &maxgf_cur, &maxgc_cur, &maxgr_cur, NULL, NULL, NULL, NULL, NULL);
    if      (status == eslEFORMAT) cm_Fail("Rereading alignment %d for merging, parse error:\n%s\n", ai+1, afp->errbuf);
    else if (status == eslEINVAL)  cm_Fail("Rereading alignment %d for merging, parse error:\n%s\n", ai+1, afp->errbuf);
    else if (status != eslOK)      cm_Fail("Rereading alignment %d for merging, parse error:\n%s\n", ai+1, afp->errbuf);

    msaA[ai]->abc = cfg->abc; 
    if(msaA[ai]->rf == NULL) ESL_FAIL(eslEINCONCEIVABLE, errbuf, "When rereading alignment %d for merging, no RF annotation found.", ai+1);
    cur_clen = 0;
    for(apos = 0; apos < (int) alen_cur; apos++) { 
      if((! esl_abc_CIsGap(msaA[ai]->abc, msaA[ai]->rf[apos])) && (! esl_abc_CIsMissing(msaA[ai]->abc, msaA[ai]->rf[apos]))) cur_clen++;
    }
    if(cur_clen != cm->clen) ESL_FAIL(eslEINCONCEIVABLE, errbuf, "When rereading alignment %d for merging, consensus length wrong (%d, when %d was expected)", ai, cur_clen, cm->clen);
    maxname = ESL_MAX(maxname, maxname_cur); 
    maxgf   = ESL_MAX(maxgf, maxgf_cur); 
    maxgc   = ESL_MAX(maxgc, maxgc_cur); 
    maxgr   = ESL_MAX(maxgr, maxgr_cur); 
    msaA[ai]->alen = alen_cur;
    alenA[ai]      = alen_cur; /* to remember total width of aln to expect in second pass */
    nseq_tot += nseq_cur;
    if(ngs_cur > 0) gs_exists = TRUE; 
      
    /* determine max number inserts and ELs between each position */
    update_maxins_and_maxel(msaA[ai], cm->clen, msaA[ai]->alen, maxins, maxel);
  }
  /* final check, make sure we've read all msas from the file, we should have, we only printed nali */
  status = esl_msafile2_ReadInfoPfam(afp, NULL, cfg->abc, -1, NULL, NULL, NULL, 
				     NULL, NULL, NULL, NULL, NULL, NULL, NULL, 
				     NULL, NULL, NULL, NULL, NULL);
  if(status != eslEOF) ESL_FAIL(status, errbuf, "More alignments in temp file than expected.");
  esl_msafile2_Close(afp);
  
  /********************************************
   * Merge all alignments into the merged MSA *
   ********************************************/

  /* We allocate space for all sequences, but leave sequences as NULL
   * (nseq = -1).  We didn't store the sequences on the first pass
   * through the alignment files, and we'll never allocate space for
   * the sequences in fmsa, we'll just output them as we reread them
   * on another pass through the individual alignments. If we read >=
   * 1 GS line in any of the temporary alignments, we need to do an
   * additional pass through them, outputting only GS data. Then, in a
   * final (3rd) pass we'll output aligned data.
   */     
  fmsa = esl_msa_Create(nseq_tot, -1); 
  /*alen_fmsa = cm->clen + esl_vec_ISum(maxins, (cm->clen+1));*/

  /* if there was any GS annotation in any of the individual alignments,
   * do second pass through alignment files, outputting GS annotation as we go. */
  if(gs_exists) { 
    if((status = esl_msafile2_Open(tmpfile, NULL, &afp)) != eslOK) cm_Fail("unable to open temp file %s for reading on second pass", tmpfile);
    for(ai = 0; ai < nali; ai++) { 
      regurg_header = (ai == 0) ? TRUE : FALSE;
      regurg_gf     = (ai == 0) ? TRUE : FALSE;
      status = esl_msafile2_RegurgitatePfam(afp, cfg->ofp, 
					    maxname, maxgf, maxgc, maxgr, /* max width of a seq name, gf tag, gc tag, gr tag */
					    regurg_header, /* regurgitate stockholm header ? */
					    FALSE,         /* regurgitate // trailer ? */
					    regurg_header, /* regurgitate blank lines */
					    regurg_header, /* regurgitate comments */
					    regurg_gf,     /* regurgitate GF ? */
					    TRUE,          /* regurgitate GS ? */
					    FALSE,         /* regurgitate GC ? */
					    FALSE,         /* regurgitate GR ? */
					    FALSE,         /* regurgitate aseq ? */
					    NULL,          /* output all seqs, not just those stored in a keyhash */
					    NULL,          /* output all seqs, don't skip those listed in a keyhash */
					    NULL,          /* useme,  irrelevant, we're only outputting GS */
					    NULL,          /* add2me, irrelevant, we're only outputting GS */
					    alenA[ai], /* alignment length, as we read it in first pass (inserts may have been removed since then) */
					    '.', NULL, NULL);
      if(status == eslEOF) cm_Fail("Second pass, error out of temp alignments too soon, when trying to read aln %d", ai);
      if(status != eslOK)  cm_Fail("Second pass, error reading temp alignment %d %s", ai, afp->errbuf); 
      fflush(cfg->ofp);
    }
    esl_msafile2_Close(afp);
    fprintf(cfg->ofp, "\n"); /* a single blank line to separate GS annotation from aligned data */
  }
  /* do another (either second or third) pass through alignment files, outputting aligned sequence data (and GR) as we go */

  if((status = esl_msafile2_Open(tmpfile, NULL, &afp)) != eslOK) cm_Fail("unable to open temp file %s for reading on second (or third) pass", tmpfile);

  for(ai = 0; ai < nali; ai++) { 
    /* determine how many all gap columns to insert after each alignment position
     * of the temporary msa when copying it to the merged msa */
    if((status = determine_gap_columns_to_add(msaA[ai], maxins, maxel, cm->clen, &(ngap_insA), &(ngap_elA), &(ngap_eitherA), errbuf)) != eslOK) 
      cm_Fail("error determining number of all gap columns to add to temp alignment %d\n%s", ai, errbuf);
    regurg_header = ((! gs_exists) && (ai == 0)) ? TRUE : FALSE;
    regurg_gf     = ((! gs_exists) && (ai == 0)) ? TRUE : FALSE;

    status = esl_msafile2_RegurgitatePfam(afp, cfg->ofp,
					  maxname, maxgf, maxgc, maxgr, /* max width of a seq name, gf tag, gc tag, gr tag */
					  regurg_header,  /* regurgitate stockholm header ? */
					  FALSE,          /* regurgitate // trailer ? */
					  regurg_header,  /* regurgitate blank lines */
					  regurg_header,  /* regurgitate comments */
					  regurg_gf,      /* regurgitate GF ? */
					  FALSE,          /* regurgitate GS ? */
					  FALSE,          /* regurgitate GC ? */
					  TRUE,           /* regurgitate GR ? */
					  TRUE,           /* regurgitate aseq ? */
					  NULL,           /* output all seqs, not just those stored in a keyhash */
					  NULL,           /* output all seqs, don't skip those stored in a keyhash */
					  NULL,           /* useme, not nec b/c we want to keep all columns */
					  ngap_eitherA,   /* number of all gap columns to add after each apos */
					  alenA[ai],      /* alignment length, as we read it in first pass, not strictly necessary */
					  '.', NULL, NULL);
    if(status == eslEOF) cm_Fail("Second pass, error out of alignments too soon, when trying to read temp aln %d", ai);
    if(status != eslOK)  cm_Fail("Second pass, error reading temp alignment %d: %s", ai, afp->errbuf); 
    if(ai == 0) { 
      /* create the GC SS_cons and GC RF to print from the first alignment,
       * we use the first alignment b/c this is the one potentially with rewritten pknots
       * from --withpknots.
       */
      inflate_gc_with_gaps_and_els(cfg->ofp, msaA[ai], ngap_insA, ngap_elA, &ss_cons2print, &rf2print);
    }
    free(ngap_insA);
    free(ngap_elA);
    free(ngap_eitherA);
    
    esl_msa_Destroy(msaA[ai]);
    msaA[ai] = NULL;
    fflush(cfg->ofp);
  }
  /* output SS_cons and RF */
  margin = maxname+1;
  if (maxgc > 0 && maxgc+6         > margin) margin = maxgc+6;
  if (maxgr > 0 && maxname+maxgr+7 > margin) margin = maxname+maxgr+7; 
  fprintf(cfg->ofp, "#=GC %-*s %s\n", margin-6, "SS_cons", ss_cons2print);
  /* #=GC PP_cons (HMM-only alignment): consensus columns only, as
   * p7_tracealign_Seqs() writes it; '.' in insert columns. Between
   * SS_cons and RF, where the Stockholm writer puts it. */
  if(ppcons != NULL) {
    int cpos = 0;
    ESL_ALLOC(ppcons2print, sizeof(char) * (strlen(rf2print)+1));
    for(apos = 0; rf2print[apos] != '\0'; apos++) {
      if((! esl_abc_CIsGap(cfg->abc, rf2print[apos])) && (! esl_abc_CIsMissing(cfg->abc, rf2print[apos]))) ppcons2print[apos] = ppcons[cpos++];
      else                                                                                                   ppcons2print[apos] = '.';
    }
    ppcons2print[apos] = '\0';
    fprintf(cfg->ofp, "#=GC %-*s %s\n", margin-6, "PP_cons", ppcons2print);
  }
  fprintf(cfg->ofp, "#=GC %-*s %s\n", margin-6, "RF", rf2print);
  /* #=GC bp_cons (conservation) and #=GC bp_cov (covariation / mutual information):
   * cross-block family lines. The shared accumulator carries the canonical-fraction
   * counts and, when --bpcov was set, the per-pair joint nt tables. Emitted after
   * SS_cons/RF in the order bp_cons, bp_cov (same as the single-block in-memory
   * output); each tag is 7 chars like "SS_cons", so they share the margin. Which
   * line(s) print depends on the flags, independent of each other. */
  if(cfg->bpcons_acc != NULL) {
    if(esl_opt_GetBoolean(go, "--bpcons")) {
      if((status = cm_alignment_bpcons_acc_Finalize(cm, errbuf, cfg->bpcons_acc, rf2print, &bpcons2print)) != eslOK)
        cm_Fail("error finalizing #=GC bp_cons for the merged alignment:\n%s", errbuf);
      fprintf(cfg->ofp, "#=GC %-*s %s\n", margin-6, "bp_cons", bpcons2print);
    }
    if(esl_opt_GetBoolean(go, "--bpcov")) {
      if((status = cm_alignment_bpcov_acc_Finalize(cm, errbuf, cfg->bpcons_acc, rf2print, &bpcov2print)) != eslOK)
        cm_Fail("error finalizing #=GC bp_cov for the merged alignment:\n%s", errbuf);
      fprintf(cfg->ofp, "#=GC %-*s %s\n", margin-6, "bp_cov", bpcov2print);
    }
    cm_alignment_bpcons_acc_Destroy(cfg->bpcons_acc);
    ((struct cfg_s *) cfg)->bpcons_acc = NULL;  /* transient per-CM merge state; reset for any subsequent CM */
  }
  fprintf(cfg->ofp, "//\n");

  esl_msafile2_Close(afp);

  if(ss_cons2print != NULL) free(ss_cons2print);
  if(rf2print != NULL) free(rf2print);
  if(bpcons2print != NULL) free(bpcons2print);
  if(bpcov2print  != NULL) free(bpcov2print);
  if(ppcons2print != NULL) free(ppcons2print);
  if(alenA != NULL)  free(alenA);
  if(msaA != NULL)   free(msaA);
  if(maxins != NULL) free(maxins);
  if(maxel != NULL)  free(maxel);
  if(fmsa != NULL)   esl_msa_Destroy(fmsa);
  return eslOK;

 ERROR: 
  esl_fatal("Out of memory. Reformat to Pfam with `easel reformat` and try `easel alimerge --small`.");
  return eslEMEM; /*NEVERREACHED*/
}

/* Function: update_maxins_and_maxel
 * Date:     EPN, Sun Nov 22 09:40:48 2009
 * 
 * Update maxins[] and maxel[], arrays that keeps track of the
 * max number of inserted ('.' gap #=GC RF) columns and inserted EL
 * emissions ('~' gap #=GC RF) columns before each cpos (consensus
 * (non-gap #=GC RF) column)
 *
 * Consensus columns are index [0..cpos..clen].
 * 
 * max{ins,el}[0]      is number of {IL/IR inserts, EL inserts} before 1st cpos.
 * max{ins,el}[clen-1] is number of {IL/IR inserts, EL inserts} before final cpos.
 * max{ins,el}[clen]   is number of {IL/IR inserts, EL inserts} after  final cpos.
 * 
 * Caller has already checked that msa->rf != NULL
 * and its non-gap length is clen. If we find either
 * of these is not true, we die (but this shouldn't happen).
 * 
 * Returns: void.
 */
void
update_maxins_and_maxel(ESL_MSA *msa, int clen, int64_t alen, int *maxins, int *maxel) 
{
  int apos;
  int cpos = 0;
  int nins = 0;
  int nel = 0;

  for(apos = 0; apos < alen; apos++) { 
    if(esl_abc_CIsGap(msa->abc, msa->rf[apos])) { 
      nins++;
    }
    else if (esl_abc_CIsMissing(msa->abc, msa->rf[apos])) { 
      nel++;
    }
    else {
      maxins[cpos] = ESL_MAX(maxins[cpos], nins);
      maxel[cpos]  = ESL_MAX(maxel[cpos], nel);
      cpos++;
      nins = 0;
      nel = 0;
    }
  }
      
  /* update final value, max{ins,el}[clen+1], the number of inserts
   * after the final consensus position */
  maxins[cpos] = ESL_MAX(maxins[cpos], nins);
  maxel[cpos]  = ESL_MAX(maxel[cpos], nel);
  if(cpos != clen) cm_Fail("Unexpected error in update_maxins_and_maxel(), expected clen (%d) not equal to actual clen (%d).\n", clen, cpos);

  return;
}

/* determine_gap_columns_to_add
 *                   
 * Given <maxins> and <maxel>, two arrays of the number of gap RF
 * (inserts) positions and '~' RF (EL inserts) after each non-gap RF 
 * (consensus) position in the eventual final merged alignment, 
 * calculate how many inserts and missing data inserts
 * we need to add at each position of <msa> to expand it out to the 
 * appropriate size of the eventual merged alignment.
 * 
 * max{ins,el}[0]      is number of inserts,ELs before 1st cpos in merged aln
 * max{ins,el}[cpos]   is number of inserts,ELs after  final cpos in merged aln
 *                             for cpos = 1..clen 
 * clen is the number of non-gap RF positions in msa (and in eventual merged msa).             
 * 
 * We allocate fill and return ret_ngap_insA[0..msa->alen], ret_ngap_elA[0..msa->alen], 
 * and ret_ngap_eitherA[0..msa->alen] here.
 *
 * ret_n{ins,el}gapA[0]      is number of inserts,ELs to add before 1st position of msa 
 * ret_n{ins,el}gapA[apos]   is number of inserts,ELs to add after alignment position apos
 *                             for apos = 1..msa->alen
 * 
 * ret_ngap_eitherA[apos] = ngap_insA[apos] + ngap_elA[apos]
 * 
 * This is similar to the esl_msa.c helper function of the same name,
 * but that function does not bother with missing data '~'.
 * 
 * Returns eslOK on success.
 *         eslEMEM on memory alloaction error 
 *         eslERANGE if a value exceeds what we expected (based on earlier
 *                   checks before this function was entered).
 *         if !eslOK, errbuf if filled.
 */
int
determine_gap_columns_to_add(ESL_MSA *msa, int *maxins, int *maxel, int clen, int **ret_ngap_insA, int **ret_ngap_elA, int **ret_ngap_eitherA, char *errbuf)
{
  int status;
  int apos;
  int prv_cpos = 0;  /* alignment position corresponding to consensus position cpos-1 */
  int cpos = 0;
  int nins = 0;
  int nel = 0;
  int *ngap_insA = NULL;
  int *ngap_elA = NULL;
  int *ngap_eitherA = NULL;

  /* contract check */
  if(maxel[0]     != 0)    ESL_FAIL(eslEINVAL, errbuf, "missing characters exist prior to first cpos, this shouldn't happen.\n");
  if(msa->ss_cons == NULL) ESL_FAIL(eslEINVAL, errbuf, "MSA's SS_cons is null in determine_gap_columns_to_add.\n");

  ESL_ALLOC(ngap_insA, sizeof(int) * (msa->alen+1));
  ESL_ALLOC(ngap_elA, sizeof(int) * (msa->alen+1));
  ESL_ALLOC(ngap_eitherA, sizeof(int) * (msa->alen+1));
  esl_vec_ISet(ngap_insA, (msa->alen+1), 0);
  esl_vec_ISet(ngap_elA, (msa->alen+1), 0);
  esl_vec_ISet(ngap_eitherA, (msa->alen+1), 0);
  
  for(apos = 0; apos < msa->alen; apos++) { 
    if(esl_abc_CIsMissing(msa->abc, msa->rf[apos])) { 
      nel++;
      if(nins > 0) ESL_FAIL(eslEINVAL, errbuf, "after nongap RF pos %d, %d gap columns precede a missing data column (none should)", cpos, nins);
    }
    else if(esl_abc_CIsGap(msa->abc, msa->rf[apos])) { 
      nins++;
    }
    else { /* a consensus position */
      /* a few sanity checks */
      if(nins > maxins[cpos])  ESL_FAIL(eslEINCONCEIVABLE, errbuf, "%d inserts before cpos %d greater than max expected (%d).\n", nins, cpos, maxins[cpos]); 
      if(nel  > maxel[cpos]) ESL_FAIL(eslEINCONCEIVABLE, errbuf, "%d EL inserts before cpos %d greater than max expected (%d).\n", nel, cpos, maxel[cpos]); 

      if (cpos == 0) { 
	if(nel != 0) ESL_FAIL(eslEINVAL, errbuf, "found missing chars prior to first cpos, shouldn't happen\n");
	ngap_insA[prv_cpos]  = maxins[cpos] - nins; /* inserts before first position: flush right (so add all-gap columns after leftmost column) */
	/* we already checked that maxel[0] is 0 during contract check above */
      }
      else {
	/* Determine where to place inserts and/or missing data.
	 * Handle each of 4 possibilities separately, note that if 
	 * maxins[cpos] == 0 then nins == 0, and if maxel[cpos] == 0 then nel == 0 (see sanity check above). 
	 */
	if(maxins[cpos] >  0 && maxel[cpos] == 0) { /* most common case */
	  ngap_insA[prv_cpos + 1 + (nins/2)] = maxins[cpos] - nins; /* internal cpos: split */
	}
	else if(maxins[cpos] == 0 && maxel[cpos] > 0) { 
	  ngap_elA[prv_cpos + 1 + (nel/2)] = maxel[cpos] - nel; /* internal cpos: split */
	}
	else if(maxins[cpos] >  0 && maxel[cpos] > 0) { 
	  /* Rule is (as of SVN r4271, and version 1.1rc2) that 
	   * ELs always come before (5' of) insertions, even for the
	   * rare case of a MATP node immediately prior to an END node.
	   */
	  ngap_elA[prv_cpos  + 1 +       (nel/2)]  = maxel[cpos]  - nel;  /* internal cpos: split */
	  ngap_insA[prv_cpos + 1 + nel + (nins/2)] = maxins[cpos] - nins; /* internal cpos: split */
	}
	/* final case is if (maxins[cpos] == 0 && maxel[cpos] == 0) 
	 * in this case we do nothing. 
	 */
      }

      cpos++;
      prv_cpos = apos;
      nins = 0;
      nel = 0;
    }
  }
  /* first, validate that clen is what it should be */
  if(cpos != clen) { 
    if(ngap_insA != NULL) free(ngap_insA);
    if(ngap_elA != NULL) free(ngap_elA);
    if(ngap_eitherA != NULL) free(ngap_eitherA);
    ESL_FAIL(eslEINCONCEIVABLE, errbuf, "consensus length (%d) is not the expected length (%d).", cpos, clen);
  }
  
  if(maxins[cpos] > 0 && maxel[cpos] == 0) { /* most common case */
    ngap_insA[prv_cpos + 1 + nins] = maxins[cpos] - nins; /* flush left inserts (no missing) */
  }
  else if(maxins[cpos] == 0 && maxel[cpos] > 0) { 
    ngap_elA[prv_cpos + 1 + nel] = maxel[cpos] - nel; /* flush left ELs (no gaps) */
  }
  else if(maxins[cpos] > 0 && maxel[cpos] > 0) { 
    /* missing data (ELs) is always 5' of gaps */
    ngap_elA[prv_cpos + 1 + nel]         = maxel[cpos] - nel; /* flush left */
    ngap_insA[prv_cpos + 1 + nel + nins] = maxins[cpos] - nins; /* flush left, after ELs */
  }

  /* determine ngap_eitherA[], the number of gaps due to either inserts or missing data after each apos */
  for(apos = 0; apos <= msa->alen; apos++) { 
    ngap_eitherA[apos] = ngap_insA[apos] + ngap_elA[apos];
  }

  *ret_ngap_insA  = ngap_insA;
  *ret_ngap_elA = ngap_elA;
  *ret_ngap_eitherA = ngap_eitherA;

  return eslOK;

 ERROR: 
  if(ngap_insA  != NULL) free(ngap_insA);
  if(ngap_elA != NULL) free(ngap_elA);
  if(ngap_eitherA != NULL) free(ngap_eitherA);
  ESL_FAIL(status, errbuf, "Memory allocation error.");
  return status; /*NEVERREACHED*/
}

/* inflate_gc_with_gaps_and_els
 *                   
 * Given an MSA and two arrays specifying the number of inserts '.'
 * and EL inserts '~' to add after each position, create the 
 * SS_cons and RF strings to output for the merged alignment
 * after adding the gaps and missing data symbols ('~') and
 * return them in ret_ss_cons2print and ret_rf2print. Caller
 * is responsible for freeing them.
 *
 * Returns void. If something unexpected occurs, including an 
 * allocation error, we die here and print error message.
 */
void
inflate_gc_with_gaps_and_els(FILE *ofp, ESL_MSA *msa, int *ngap_insA, int *ngap_elA, char **ret_ss_cons2print, char **ret_rf2print) 
{
  int status;
  int apos  = 0;
  int apos2print  = 0;
  int i;
  int alen2print = 0;
  char *rf2print;
  char *ss_cons2print;

  alen2print = msa->alen + esl_vec_ISum(ngap_insA, msa->alen+1) + esl_vec_ISum(ngap_elA, msa->alen+1);
  ESL_ALLOC(rf2print,      sizeof(char) * (alen2print+1));
  ESL_ALLOC(ss_cons2print, sizeof(char) * (alen2print+1));
  rf2print[alen2print] = '\0';
  ss_cons2print[alen2print] = '\0';

  if(msa->ss_cons == NULL) cm_Fail("Error: trying to add inserts to SS_cons, but unexpectedly it doesn't exist.");
  if(msa->rf      == NULL) cm_Fail("Error: trying to add inserts to SS_cons, but unexpectedly it doesn't exist.");
  for(apos = 0; apos <= msa->alen; apos++) { 
    /* ELs always come before (5' of) inserts */
    for(i = 0; i < ngap_elA[apos]; i++) { 
      rf2print[apos2print] = '~';
      ss_cons2print[apos2print++] = '~';
    }
    for(i = 0; i < ngap_insA[apos]; i++) { 
      rf2print[apos2print] = '.';
      ss_cons2print[apos2print++] = '.';
    }
    if(apos < msa->alen) { 
      rf2print[apos2print]        = msa->rf[apos];
      ss_cons2print[apos2print++] = msa->ss_cons[apos];
    }	
  }    
  
  *ret_ss_cons2print = ss_cons2print;
  *ret_rf2print = rf2print;
  
  return;
  
 ERROR:
  cm_Fail("Allocation error when creating final alignment RF and SS_cons.");
  return; /* NEVERREACHED */
}

/* configure_root_inserts
 *                   
 * Modify the transition probabilities into and out of the 
 * ROOT_IL and ROOT_IR states. 
 * The motivation is to allow cmalign to more accurately
 * align sequences that have extra nonhomologous sequence
 * on the ends. Defaultly-paramaterized models (especially
 * those with zero basepairs) tend to mess up the alignment
 * at the ends if there are extra nucleotides. 
 *
 * The value of 'prob' was limited to be 0. < prob < 0.4 by
 * getopts but we also do a sanity check here.
 * 
 * Returns void.
 */
void
configure_root_inserts(CM_t *cm, float to_insert_prob, float self_insert_prob)
{
  float state0_sum = 0.; /* will store cumulative prob of transitinos out of state 1 */
  float state1_sum = 0.; /* will store cumulative prob of transitinos out of state 1 */
  float state2_sum = 0.; /* will store cumulative prob of transitinos out of state 1 */

  if((to_insert_prob <= 0.) || to_insert_prob > 0.4) { 
    cm_Fail("ERROR with --flanktoins <x>, <x> should be > 0. and < 0.4");
  }
  if((to_insert_prob <= 0.) || to_insert_prob > 0.4) { 
    cm_Fail("ERROR with --flankselfins <x>, <x> should be > 0. and < 0.9");
  }
  if((to_insert_prob + self_insert_prob) > 0.95) { 
    cm_Fail("ERROR with --flanktoins <x1> and --flankselfins <x2>, <x1> + <x2> must be less than 0.95");
  }

  /* Deal with transitions out of ROOT_S first 
   * first  transition out of ROOT_S is always to ROOT_IL 
   * second transition out of ROOT_S is always to ROOT_IR 
   * third  transition out of ROOT_S is always to 'match' state in split set of next node, e.g. MATL_ML, MATR_MR, MATP_MP or BIF_B 
   * remaining number of transitions depend on next node type, but are all 'delete' states (unless BIF) 
   */
  cm->t[0][0] = to_insert_prob;   /* ROOT_S  -> ROOT_IL */
  cm->t[0][1] = to_insert_prob;   /* ROOT_S  -> ROOT_IR */
  state0_sum = to_insert_prob + to_insert_prob;

  cm->t[1][0] = self_insert_prob; /* ROOT_IL -> ROOT_IL */
  cm->t[1][1] = to_insert_prob;   /* ROOT_IL -> ROOT_IR */
  state1_sum = self_insert_prob + to_insert_prob;

  cm->t[2][0] = self_insert_prob; /* ROOT_IR -> ROOT_IR */
  state2_sum = self_insert_prob;
  
  /* 3/4 of the remaining to_insert_probability goes to the match state, unless BIF_B */
  if(cm->ndtype[1] == BIF_nd) { 
    cm->t[0][2] = 1. - state0_sum; /* ROOT_S  -> BIF_B */

    cm->t[1][2] = 1. - state1_sum; /* ROOT_IL -> BIF_B */

    cm->t[2][1] = 1. - state2_sum; /* ROOT_IR -> BIF_B */
  }
  else if(cm->ndtype[1] == MATP_nd) { 
    cm->t[0][2] =  (1. - state0_sum) * 0.75;       /* ROOT_S -> MATP_MP */
    cm->t[0][3] = ((1. - state0_sum) * 0.25) / 3.; /* ROOT_S -> MATP_ML */
    cm->t[0][4] = ((1. - state0_sum) * 0.25) / 3.; /* ROOT_S -> MATP_MR */
    cm->t[0][5] = ((1. - state0_sum) * 0.25) / 3.; /* ROOT_S -> MATP_D */

    cm->t[1][2] =  (1. - state1_sum) * 0.75;       /* ROOT_IL -> MATP_MP */
    cm->t[1][3] = ((1. - state1_sum) * 0.25) / 3.; /* ROOT_IL -> MATP_ML */
    cm->t[1][4] = ((1. - state1_sum) * 0.25) / 3.; /* ROOT_IL -> MATP_MR */
    cm->t[1][5] = ((1. - state1_sum) * 0.25) / 3.; /* ROOT_IL -> MATP_D */

    cm->t[2][1] =  (1. - state2_sum) * 0.75;       /* ROOT_IR -> MATP_MP */
    cm->t[2][2] = ((1. - state2_sum) * 0.25) / 3.; /* ROOT_IR -> MATP_ML */
    cm->t[2][3] = ((1. - state2_sum) * 0.25) / 3.; /* ROOT_IR -> MATP_MR */
    cm->t[2][4] = ((1. - state2_sum) * 0.25) / 3.; /* ROOT_IR -> MATP_MR */
  }  
  else if((cm->ndtype[1] == MATL_nd) || (cm->ndtype[1] == MATR_nd)) { 
    cm->t[0][2] = (1. - state0_sum) * 0.75; /* ROOT_S -> MAT{L,R}_M{L,R} */
    cm->t[0][3] = (1. - state0_sum) * 0.25; /* ROOT_S -> MAT{L,R}_D */

    cm->t[1][2] = (1. - state1_sum) * 0.75; /* ROOT_IL -> MAT{L,R}_M{L,R} */
    cm->t[1][3] = (1. - state1_sum) * 0.25; /* ROOT_IL -> MAT{L,R}_D */

    cm->t[2][1] = (1. - state2_sum) * 0.75; /* ROOT_IR -> MAT{L,R}_M{L,R} */
    cm->t[2][2] = (1. - state2_sum) * 0.25; /* ROOT_IR -> MAT{L,R}_D */
  }  
  else { 
    cm_Fail("ERROR, with --flankins, unexpected second node type, not one of BIF, MATP, MATL or MATR");
  }

  /* should already be normalized, but to be safe: */
  esl_vec_FNorm(cm->t[0], cm->cnum[0]);
  esl_vec_FNorm(cm->t[1], cm->cnum[1]);
  esl_vec_FNorm(cm->t[2], cm->cnum[2]);

  return;
}

