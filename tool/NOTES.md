# GeneWeaver

GeneWeaver is a self-training prokaryotic gene finder.  It reads a FASTA file
of genomic DNA, learns a codon model from the input itself, decides which stop
codons the input actually uses, and writes one GFF3 `CDS` row per predicted
protein coding gene.

* Entry point: `genecaller/run.sh <genome.fna> <out.gff3> <threads>`
* Build: `genecaller/build.sh` (g++ -O2 -std=c++17 -pthread, single
  translation unit `genecaller/src/main.cpp`).  `run.sh` calls `build.sh`
  itself when the binary is missing, so the tool also works if it is copied
  without a build step.
* Device: CPU only.  No GPU code is used or required.
* Version: 0.1.0 (`genecaller/tool.json`)

## Algorithm

### 1. Coding model

The model is a three-periodic Markov model over the 64 codons: for every
phase `p` of the reading frame and every codon `c` it stores

    lo[p][c] = log P(codon c | phase p, coding) - log P(codon c | background)

The background is a 64-way codon distribution estimated from the parts of the
input that the first gene calling pass did not cover.  The three phases are
defined relative to the **start codon of a gene**, because that is how the
dynamic program indexes them (a gene that starts at codon `j` of a frame grid
uses alignment `a = j mod 3`, and its codon `t` has phase `(t-j) mod 3`).

Training is self-contained:

1. **Segments.**  For every contig, both strands and all three frame grids,
   the sequence is cut at in-frame stop codons.  A segment is the stretch
   between two consecutive stops, including the closing stop.
2. **Start anchor.**  The first `ATG`, `GTG` or `TTG` of a segment is taken as
   the translation start; codons before it are ignored.  Segments without such
   a codon are not used.
3. **Pass 0.**  Codons from the anchor to the stop are counted per phase.
4. **EM rounds (3).**  For every segment the anchor that maximises the mean
   log likelihood of the segment is re-estimated (the anchor also fixes the
   phase), segments whose best mean log likelihood is below `emKeepThresh`
   are dropped, and the model is refitted.
5. **Normalisation.**  The model is rescaled so that a coding codon is worth
   one unit of log odds.  All thresholds are then expressed in "codons of
   coding evidence" and are independent of the taxon.

### 2. Genetic code

The code is never given, and a stop codon can be reassigned (TGA in code 4
and code 25, TAG in some phages).  GeneWeaver decides this from the data:

* The first pass uses the standard code (TAA, TAG, TGA).
* For every predicted gene the coding evidence of the 30 codons that follow
  the stop codon in the same reading frame is measured (best of the three
  phase alignments of the model).  A real stop is followed by non-coding
  DNA and scores negative; a reassigned stop sits inside a coding region
  and its continuation scores near zero or positive.
* The three stop types are compared with each other: the organism's own
  other stop types provide the background.  A stop type whose continuation is
  more than `codeReassignDelta` (6 log odds units) above that background is
  declared not to be a stop.  At least `codeMinStops` (15) genes of a type
  and 20 genes in total are required, so small inputs keep the standard code.
* The decision is made per cluster (see below), the model is retrained with
  the new stop set and the genes are called again.  The test is repeated once
  with the new model, so that two reassigned stop types are found.

### 3. Gene calling

A dynamic program runs on each strand of every contig.

* State: three frame grids x three phase alignments (9 slots).  For each
  slot the program keeps the best "start prefix" value, i.e. the best chain
  value minus the coding score accumulated before the start, plus the start
  bonus of the start codon.
* Coding score: a running prefix sum of the codon log odds of the grid for
  each of the three alignments.
* Start candidates: `ATG`, `GTG`, `TTG` get a bonus of -128, -176 and -176
  units, any other codon -256 units, and a gene that starts at a contig
  border -160 units.  Because the model is normalised to one unit per coding
  codon, these numbers are "number of coding codons that the gene must pay
  for".  The value is the main precision/recall knob.
* Stop codons: when a stop is met, the best start prefix of the three
  alignments of that grid is added to the coding prefix and a chain entry is
  created.  The slots of the grid are reset, so a gene can never contain an
  in-frame stop.
* Chain: the entries point to their predecessor, so the best chain of
  non-overlapping genes is reconstructed in linear time.  Up to four bases of
  overlap between two genes of the same strand are allowed, because bacterial
  genes frequently overlap by a few bases (20 bases by default).
* Genes shorter than `minLen` (60 bases) are dropped.

### 4. Cross-strand competition

Both strands are called independently, which produces genes that overlap on
opposite strands.  In a second round each base of a contig is charged the
difference between the coding evidence of the better and the worse strand
(per base, best frame), and both strands are called again with this penalty
added to the codon score.  The penalty is small (`competeLambda` = 0.02 per
base) and only one round is used.

### 5. Mixed and short inputs

* Contigs are clustered by composition (16 features: GC content, dinucleotide
  frequencies and similar) with k-means; the number of clusters is chosen by
  the silhouette criterion and is capped.  Every cluster gets its own codon
  model, its own genetic code and its own calling pass, so a file that mixes
  several genomes with different codon usage is handled per group.
* A contig that is too short to hold a gene is still scanned; the model of
  its cluster is used.  The whole pipeline therefore works on inputs of a
  few hundred bases as well as on multi-megabase genomes.

## Workflow

Inputs: one FASTA file with opaque contig names, and the requested number of
threads.

| stage | source file | output |
|---|---|---|
| read FASTA, build reverse complements | `genecaller/src/main.cpp` (`readFasta`, `revComp`) | `std::vector<Contig>` |
| cluster contigs by composition | `computeFeatures`, `kmeans` | cluster assignment |
| collect stop-delimited segments | `collectSegments` | `std::vector<Segment>` |
| fit the 3-periodic codon model | `trainModel`, `countsToModel`, `modelStrength` | `Model` |
| first gene call | `callContig` -> `callStrand` | `std::vector<Gene>` |
| background estimate and refit | `estimateBackground` | refined `Model` |
| genetic code decision | `stopContext`, `chooseCode` | per-cluster stop set |
| retrain and recall if the code changed | `trainAndCall` | final `Model`, `Gene` set |
| cross-strand competition | `strandLogOdds`, `compete` | final `Gene` set |
| write GFF3 | `main` | `out.gff3` |

The thread argument is accepted and validated, but the current implementation
is single threaded; see Limits.

Exact commands used during development (from the `work/` directory):

```sh
# build
genecaller/build.sh

# run one item
genecaller/run.sh ../dev/mini/i01/genome.fna /tmp/i01.gff3 4

# score all development items with the official scorer
python3 score_dev.py

# parameter sweeps (start bonus scale, competition lambda, forced stop mask)
python3 sweep.py i01,i02,i03,i04,i05 1.0,0.8,1.2 GW_ROUNDS=0
GW_MASK=3 GW_CODESTAT=1 genecaller/geneweaver ../dev/mini/i03/genome.fna /tmp/t.gff3 1
```

## References

* No external code, tables or annotations were used.  The implementation is
  written from scratch in C++17 and all parameters are fitted on the input
  itself; the only fitted constants (start bonuses, thresholds) were tuned on
  the five supplied development items.
* Methodological background that the design follows, read as general
  knowledge and not copied: self-training gene finders that start from long
  open reading frames, use a 3-periodic codon model and score every candidate
  gene against it (as described for Prodigal by Hyatt et al. 2010,
  "Prodigal: prokaryotic gene recognition in microbial genomes",
  *BMC Bioinformatics* 11:119) and for MetaGeneMark by Baranova et al. 2008,
  "MetaGeneMark: a self-training method for prediction of gene starts in
  microbial genomes", *NAR* 36:e72).

## Development results

Measured with the official scorer (`../score.py`) on the five supplied
development items, at the final settings (single run of `genecaller/run.sh`,
4 threads requested, one 2.1 GHz class machine, wall time as reported by the
wrapper):

| item | genome | F1 | precision | recall | start accuracy | wall time |
|---|---|---|---|---|---|---|
| i01 | bacterium, 669 kb | 0.9529 | 0.9713 | 0.9351 | 0.9040 | 1.1 s |
| i02 | archaeon, 656 kb, 3 contigs | 0.9100 | 0.8620 | 0.9636 | 0.8237 | 0.9 s |
| i03 | bacterium, 580 kb, code 4 | 0.8196 | 0.7424 | 0.9147 | 0.8178 | 2.1 s |
| i04 | phage, 40 kb | 0.7391 | 0.9444 | 0.6071 | 0.5294 | 0.1 s |
| i05 | phage, 5.4 kb | 0.4444 | 0.4000 | 0.5000 | 1.0000 | 0.0 s |

Mean F1 over the five development items: 0.7732.

The genetic code decision was verified on the development items: i03 (TGA is
not a stop) is detected and its F1 rises from 0.4042 with a fixed standard
code to 0.8196; i01, i02, i04 and i05 keep the standard code.  The false
positive rate of the genetic code test on the development items is 0 of 4
standard-code items.
The effect of the two main knobs was measured with `sweep.py` (the start
bonus scale multiplies the five start bonuses, 1.0 being the shipped values):
scale 0.85 gives a mean F1 of 0.7449, 1.00 gives 0.7732 and 1.15 gives
0.7707, so the shipped value sits at the optimum of the development set.  The
cross-strand penalty was swept over `GW_LAMBDA` in {0.02, 0.05, 0.1, 0.2,
0.4}; 0.02 was the best (0.7732 with the penalty, 0.7680 without), larger
values lose more than they gain.  The same-strand overlap allowance was
swept over `GW_MAXOV` in {4, 10, 20, 30, 60}: 4 gives 0.7680, 20 gives
0.7732 and 60 gives 0.7764; 20 was shipped because the gain beyond it is
inside the noise of five items.

Speed was measured only on the development items: about 1.2 s per megabase
of input (single threaded).  The runtime on the hidden 10-20 MB contig sets
was not measured, because such inputs are not available here; the observed
per-megabyte cost extrapolates to roughly 12-25 s for those items, far below
the one hour cap.

## Limits

* **Single threaded.**  The `threads` argument is read and validated, but the
  pipeline is sequential.  With about 1.2 s per megabyte the runtime stays
  well inside the caps of the task (30 min for complete genomes, 1 h for the
  contig sets), but the wall time is not competitive with the reference tools
  at 8 threads.
* **Small genomes are hard.**  On i05 (5.4 kb, 8 reference genes) the F1 is
  0.44: there is not enough sequence to fit a codon model, so the model is
  close to the background and the start/stop decisions are noisy.  The
  genetic code test deliberately keeps the standard code when fewer than 20
  genes are predicted, so a reassigned stop in a very small input is missed.
* **The genetic code test needs enough genes.**  With fewer than 15 genes of
  a stop type the test does not run.  A genome whose genes end mostly in one
  stop type could therefore be mis-assessed.
* **No upstream sequence signals.**  Only the start codon type is used as a
  start signal; there is no ribosome binding site model and no promoter
  model, so start accuracy (0.53 on i04, 0.69 on i03) is well below the
  reference tools.  The benchmark scores F1 on the 3' end, so this does not
  affect F1 directly.
* **The codon model has no explicit gene-boundary model.**  Genes are
  separated by the stop codon alone; overlapping genes of the same strand are
  handled by a fixed overlap allowance of four bases.
* **Clustering is heuristic.**  The number of clusters is chosen by a
  silhouette score on composition features; a file that mixes genomes with
  identical composition but different codon usage would be handled by one
  model.
* **Reference tools were not run.**  Prodigal, MetaGeneMark and the others
  are not installed in this environment, so no head-to-head quality or speed
  comparison was made; the numbers above are only against the supplied
  development truth.
