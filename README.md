# pdac-gecco-replication-nf

Replication of Feigin et al. 2017, *Recurrent noncoding regulatory mutations in pancreatic ductal
adenocarcinoma*, Nat Genet 49:825 (doi:10.1038/ng.3861), on a larger PDAC whole-genome cohort,
using the authors' own code: [schatzlab/GECCO](https://github.com/schatzlab/GECCO) (e2730d1) and
FunSeq2 2.1.0 ([gersteinlab/FunSeq2](https://github.com/gersteinlab/FunSeq2) dc0c857, frozen
`funseq2.1.0.tar.gz`, data context `FunSeq2.1.0_data` from the Khurana lab mirror).

Both pieces of code are fetched at pinned commits at run time; nothing of theirs is copied here.

## Steps
| process | what it does | source |
|---|---|---|
| PREP_HG19 | unique records per donor; drop donors with < 100 records or > 3 × SD (population SD); SNVs → hg19 | `process_SSMs.sh` |
| DONOR_BEDS | REF check against hg19; one BED per donor (`DO<patient>.bed`) | `process_SSMs.py` |
| EXPR_PREP | `EXP/exp_seq.cleaned` (donor, CPM, count, Ensembl ID) | `process_exp_data.py` |
| FUNSEQ | `run.sh -f <beds> -inf bed -nc` in batches | `process_ICGC_data.sh` |
| RECUR | `Funseq_SNV::recur` over all batches → `Recur.Summary` | FunSeq2 `funseq2.pl` |
| GECCO_TFP | TFP elements, TFP class mutation rates, split into 256 files | `gecco.sh`, `install_funseq2.sh` |
| GECCO_PVAL | gene within 2 kb, mutated vs other donors, permutation P | `calculate_pvalues.sh/.py` |
| GECCO_FDR | ≥ 3 mutated donors with expression, `qvalue` | `calculate_false_discovery.sh/.R` |

## Two modes
* **asis**: the original code and conventions, including
  * BED coordinates copied from ICGC SSM style (1-based, start = end for an SNV);
  * the `break` in `calculate_pvalues.sh` that stops each of the 256 splits after 100 TFPs;
  * `grep -v "E-"`, which drops expression values written in scientific notation;
  * dropping rows with P = 0 after `qvalue`;
  * `calculate_pvalues.py` stopping with IndexError at the first TFP whose gene has no
    expression values (a gene in `genes_ensembl` absent from the expression matrix), which loses
    the rest of that split; the task log says where it stopped.
* **fixed**: 0-based BED, no `break`, no `grep -v "E-"`, rows with P = 0 kept, and a TFP whose
  gene has no expression values is skipped instead of ending the split. A failure of
  `calculate_pvalues.py` fails the task (each task log has a `PVSTATS` line with mapped / tested
  / no-expression row counts). The first 611-donor run (`5i9kGXLFOgWPGI`) lacked this: its
  fixed-mode wrapper hid the IndexError, so only 43,398 rows were tested and its expression
  results are void.

## Deviations that apply to both modes
* Mutations: GRCh38 calls lifted to hg19 (strict, one chain hit). SNVs only are given to FunSeq2;
  FunSeq2 sends other records to its indel branch, which `Recur.Summary` (and so GECCO) does not
  use.
* `TFMpvalue-sc2pv` (FunSeq2 calls it to score SNV motif gains) is built from the TFM-Pvalue
  sources (Touzet & Varré 2007) at [blinard-BIOINFO/libtfmpvalue](https://github.com/blinard-BIOINFO/libtfmpvalue)
  fd24b24, with the original Makefile flags (`-O3 -DJASPAR=1 -DPROGRAM=1`), and checked on a
  test matrix. It does not change `Recur.Summary` or the GECCO steps.
* FunSeq2 runs donors in batches; `Recur.Summary` is recomputed once over all batches with
  FunSeq2's own `recur` routine, on the batch outputs joined under a single VCF header (`recur`
  does not skip `#` lines, so repeated headers would become fake recurrent variants).
* TFP elements are matched exactly (`TFP.<class>` in the ENCODE annotation, `TFP(<class>|…)` in
  `Recur.Summary`). GECCO's `grep TFP` also picks up the pseudogene
  `ENSG00000242337.1[TFP1]` (10 exons on chr3), which becomes a fake TF class; with 611 donors 3
  carry a mutation in it, so it reaches `Recur.Summary` with an empty class name and the class
  table join in `gecco.sh` fails (division by zero). The same exact match is used by EMS and the
  pathway module.
* Expression: CPM from raw counts in place of ICGC FPKM (the per-gene test is unchanged by gene
  length). Symbols mapped to Ensembl IDs with GENCODE v41.
* bedtools 2.23.0 and tabix 0.2.6 (2015 versions; FunSeq2 uses `tabix -B`); `intersectBed` and
  `fastaFromBed` are mapped onto `bedtools intersect` / `getfasta`.
* Permutations use numpy's unseeded generator, as in the original.
* If `qvalue` cannot estimate π0 (the smoother fails when the P values cover a narrow range),
  q values are computed with π0 = 1 (Benjamini–Hochberg); `fdr_summary.<mode>.tsv` says which.

## Added modules (not in GECCO)
| process | what it does |
|---|---|
| BUILD_TFM | compiles `TFMpvalue-sc2pv` for FunSeq2 (see above) |
| BUILD_COV | purity, ploidy and gene copy number per donor: PURPLE (HMF, internal, APGI) or PCAWG consensus (PACA-AU/CA PCAWG donors); `log2((CN + 0.1) / (ploidy + 0.1))` |
| GECCO_CORR | corrected expression test on the GECCO TFP → gene links and mutated-donor sets (fixed mode): voom log-CPM with precision weights, weighted model `expr ~ batch [+ purity + gene CN] + mutated`, P from permuting "mutated" within RNA batch × mutation-burden tertile (1,000 → 10,000 → 100,000 while P stays small), `qvalue`. Models: `full` (donors with covariates) and `batch` (all RNA donors). Negative control: each mutated-donor set against 20 random expressed genes on other chromosomes; P should be uniform there |
| GECCO_EMS | expression modulation score per TFP class, from the paper's Online Methods §8 (the code is not in the repository): FPKM, genes with 0 in ≥ 90 % of donors dropped, mean over donors of log2(mean proximal / mean non-proximal); activator / repressor = EMS beyond 1 SD of the mean; their class mutation rates against the rest (Wilcoxon, t test) |
| GECCO_PATHWAY | hypergeometric enrichment, MSigDB GO:BP and legacy KEGG via msigdbr (stand-in for DAVID; versions written to `pathway_versions.<mode>.tsv`; SP_PIR_KEYWORDS, PANTHER and SMART not available), Bonferroni < 0.05; lists: genes near TFPs mutated in > 5 donors, genes near recurrently mutated SUZ12 TFPs, genes near SUZ12 TFPs never recurrently mutated; universes genome and TFP-proximal |

## Optional inputs for subset runs
* `--recur_donors <file>`: donor ids (`DOPT####`, one per line). `Recur.Summary` is computed on these
  donors only; FunSeq2 output is per variant, so cached FunSeq2 tasks are reused.
* `--exp_dir <folder>`: a prepared `EXP/exp_seq.cleaned` (GECCO format: donor, normalized value,
  raw count, Ensembl gene) and `expr_donors.tsv`; `EXPR_PREP` is skipped. Used to test the
  paper's own ICGC FPKM on the donors shared with the paper.
