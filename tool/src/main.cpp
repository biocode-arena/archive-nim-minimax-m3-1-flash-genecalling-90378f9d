// GeneWeaver: self-training prokaryotic gene finder.
//
// Predicts protein coding genes from genomic DNA.  The pipeline is
//   1. read the FASTA,
//   2. infer the set of stop codons that is in use (genetic code sniffing),
//   3. train a 3-periodic codon model on the input itself (long open
//      reading frames, EM phase alignment),
//   4. call genes with a chain dynamic program over both strands,
//   5. write GFF3.
//
// The DP keeps a phase aligned coding log-odds for every codon, tracks a
// best-start prefix maximum per (frame grid, phase alignment) and builds
// chains of genes whose 3' ends are the candidate stop codons.

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

// ---------------------------------------------------------------- tables ----

static uint8_t CODON[4][4][4];       // ACGT -> 0..63
static bool    IS_STOP_STD[64];      // TAA TAG TGA
static int     START_TYPE[64];       // 0 none, 1 ATG, 2 GTG, 3 TTG, 4 alt

static inline int baseIdx(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 0;
    }
}
static inline char compChar(char c) {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': return 'A';
        default: return 'N';
    }
}

static void initTables() {
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            for (int k = 0; k < 4; ++k)
                CODON[i][j][k] = (uint8_t)(i * 16 + j * 4 + k);
    memset(IS_STOP_STD, 0, sizeof(IS_STOP_STD));
    IS_STOP_STD[CODON[3][0][0]] = true;  // TAA
    IS_STOP_STD[CODON[3][0][2]] = true;  // TAG
    IS_STOP_STD[CODON[3][2][0]] = true;  // TGA
    memset(START_TYPE, 0, sizeof(START_TYPE));
    START_TYPE[CODON[0][3][2]] = 1;  // ATG
    START_TYPE[CODON[2][3][2]] = 2;  // GTG
    START_TYPE[CODON[3][3][2]] = 3;  // TTG
    START_TYPE[CODON[0][3][3]] = 4;  // ATT
    START_TYPE[CODON[0][3][1]] = 4;  // ATC
    START_TYPE[CODON[0][3][0]] = 4;  // ATA
    START_TYPE[CODON[1][3][2]] = 4;  // CTG
}

static inline int codonAt(const std::string& s, int p) {
    return CODON[baseIdx(s[p])][baseIdx(s[p + 1])][baseIdx(s[p + 2])];
}

static std::string revComp(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) r[i] = compChar(s[s.size() - 1 - i]);
    return r;
}

// --------------------------------------------------------------- params ----

struct Params {
    double startATG = -128.0;
    double startGTG = -176.0;
    double startTTG = -176.0;
    double startAlt = -256.0;
    double startUnknown = -160.0;
    double stopBonus = 0.0;
    int    maxOverlap = 20;      // bases of same-strand overlap allowed
    int    minLen = 60;          // minimum gene length in bases
    int    minTrainCodons = 25;  // shortest segment used for training
    double competeLambda = 0.02; // penalty per doubly covered base
    int    competeRounds = 1;
    double alphaPhase = 2.0;     // smoothing of the phase model
    double alphaPool = 20.0;     // smoothing of the pooled model
    double codePreThresh = 0.10; // per codon coding score to call a site coding
    double codePostThresh = 0.10;
    int    codeMinSites = 12;
    double codeFrac = 0.55;      // fraction of coding sites that must continue
    double codeRatio = 4.0;      // stop density ratio that marks a reassigned stop
    int    codeWin = 30;         // codons of context used to test a stop codon
    int    codeMinStops = 15;    // genes of one stop type needed for a decision
    double codeReassignDelta = 6.0; // log odds above the other stops that marks a
                                    // reassigned stop
    int    emRounds = 3;
    double emKeepThresh = 0.02;  // per codon log odds to keep a training segment
    double alphaBg = 50.0;       // smoothing of the background model
    int    clustersMax = 12;
    int    threads = 1;
};

// --------------------------------------------------------------- model ----

struct Model {
    double lo[3][64];   // log odds of a codon given its phase in the gene
    double bg[64];      // background log probability per codon
    bool   ready = false;
};

// ------------------------------------------------------------ data types ---

struct Contig {
    std::string name;
    std::string seq;
};

struct Segment {
    int  contig;
    int  strand;      // 0 forward, 1 reverse
    int  frame;       // codon start residue 0..2 on that strand
    int  firstCodon;  // index of first codon in the frame grid
    int  nCodons;     // number of codons (last one is a stop)
};

struct Gene {
    int    contig;
    int    start;     // 0 based inclusive
    int    end;       // 0 based inclusive
    char   strand;
    double score;
    int    stopType;  // codon index of the stop codon (0..63)
};

// -------------------------------------------------------------- fasta io ---

static bool readFasta(const std::string& path, std::vector<Contig>& out) {
    std::ifstream in(path);
    if (!in) return false;
    std::string line, name, seq;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            if (!name.empty()) {
                Contig c;
                c.name = name;
                c.seq = seq;
                out.push_back(c);
            }
            size_t p = 1;
            while (p < line.size() && !isspace((unsigned char)line[p])) ++p;
            name = line.substr(1, p - 1);
            seq.clear();
        } else {
            for (char ch : line) {
                char u = (char)toupper((unsigned char)ch);
                if (u == 'A' || u == 'C' || u == 'G' || u == 'T') seq.push_back(u);
                else seq.push_back('A');
            }
        }
    }
    if (!name.empty()) {
        Contig c;
        c.name = name;
        c.seq = seq;
        out.push_back(c);
    }
    return !out.empty();
}

// ------------------------------------------------------- segment harvest ---

static void collectSegments(const std::vector<Contig>& contigs,
                            const std::vector<std::string>& rc,
                            const bool* isStop,
                            int minCodons,
                            std::vector<Segment>& out) {
    for (size_t c = 0; c < contigs.size(); ++c) {
        const std::string& fwd = contigs[c].seq;
        const std::string& rev = rc[c];
        int L = (int)fwd.size();
        for (int st = 0; st < 2; ++st) {
            const std::string& s = st ? rev : fwd;
            for (int f = 0; f < 3; ++f) {
                int start = 0;
                for (int j = 0;; ++j) {
                    int p = f + 3 * j;
                    if (p + 2 >= L) break;
                    if (isStop[codonAt(s, p)]) {
                        int n = j - start + 1;
                        if (n >= minCodons)
                            out.push_back({(int)c, st, f, start, n});
                        start = j + 1;
                    }
                }
            }
        }
    }
}

// --------------------------------------------------------- model fitting --

static void countsToModel(const double counts[3][64], const double* pool,
                          const double* bgProb, const Params& pr, Model& m) {
    double totalAll = 0;
    for (int c = 0; c < 64; ++c) totalAll += pool[c];
    double pooled[64];
    for (int c = 0; c < 64; ++c)
        pooled[c] = (pool[c] + pr.alphaPool * bgProb[c]) / (totalAll + pr.alphaPool);
    for (int p = 0; p < 3; ++p) {
        double tot = 0;
        for (int c = 0; c < 64; ++c) tot += counts[p][c];
        for (int c = 0; c < 64; ++c) {
            double prob = (counts[p][c] + pr.alphaPhase * pooled[c]) / (tot + pr.alphaPhase);
            m.lo[p][c] = log(prob) - log(bgProb[c]);
        }
    }
    m.ready = true;
}

// The gene start candidates inside a segment.  Only ATG, GTG and TTG are
// used as anchors: they are rare enough in intergenic DNA for the first one
// in a segment to be the real translation start with high probability.
static int findStarts(const std::string& s, int firstPos, int m,
                      const bool* isStop, int* out, int maxOut) {
    int n = 0;
    for (int j = 0; j < m && n < maxOut; ++j) {
        int p = firstPos + 3 * j;
        if (p + 2 >= (int)s.size()) break;
        int cd = codonAt(s, p);
        if (isStop[cd]) continue;
        int st = START_TYPE[cd];
        if (st >= 1 && st <= 3) out[n++] = j;
    }
    return n;
}

// Train the coding model on the given segments (EM over start anchors).
// The three phases of the model are relative to the start codon of a gene,
// because that is how the dynamic program indexes them: a gene that starts
// at codon j of a frame grid uses alignment a = j mod 3 and its codon t has
// phase (t-j) mod 3.
static void trainModel(const std::vector<Contig>& contigs,
                       const std::vector<std::string>& rc,
                       const std::vector<Segment>& segs,
                       const bool* isStop,
                       const double* bgProb,
                       const Params& pr,
                       Model& model) {
    double counts[3][64];
    double pool[64];
    memset(counts, 0, sizeof(counts));
    memset(pool, 0, sizeof(pool));

    // pass 0: anchor every segment at its first ATG/GTG/TTG
    for (size_t si = 0; si < segs.size(); ++si) {
        const Segment& sg = segs[si];
        const std::string& s = sg.strand ? rc[sg.contig] : contigs[sg.contig].seq;
        int firstPos = sg.frame + 3 * sg.firstCodon;
        int m = sg.nCodons;
        if (firstPos + 3 * m > (int)s.size()) m = (int)s.size() - firstPos;
        if (m <= 0) continue;
        int cands[8];
        int nc = findStarts(s, firstPos, m, isStop, cands, 8);
        if (nc == 0) continue;
        int jStart = cands[0];
        for (int j = jStart; j < m; ++j) {
            int p = firstPos + 3 * j;
            if (p + 2 >= (int)s.size()) break;
            int cd = codonAt(s, p);
            if (isStop[cd]) continue;
            int ph = (j - jStart) % 3;
            if (ph < 0) ph += 3;
            counts[ph][cd] += 1.0;
            pool[cd] += 1.0;
        }
    }
    countsToModel(counts, pool, bgProb, pr, model);

    // EM rounds: pick the start anchor that maximises the likelihood and
    // keep only segments that look coding.
    for (int round = 0; round < pr.emRounds; ++round) {
        memset(counts, 0, sizeof(counts));
        memset(pool, 0, sizeof(pool));
        int kept = 0;
        for (size_t si = 0; si < segs.size(); ++si) {
            const Segment& sg = segs[si];
            const std::string& s = sg.strand ? rc[sg.contig] : contigs[sg.contig].seq;
            int firstPos = sg.frame + 3 * sg.firstCodon;
            int m = sg.nCodons;
            if (firstPos + 3 * m > (int)s.size()) m = (int)s.size() - firstPos;
            if (m <= 0) continue;
            int cands[8];
            int nc = findStarts(s, firstPos, m, isStop, cands, 8);
            if (nc == 0) continue;
            int bestK = -1;
            double best = -1e300;
            for (int ci = 0; ci < nc; ++ci) {
                int k = cands[ci];
                double acc = 0;
                int cnt = 0;
                for (int j = k; j < m; ++j) {
                    int p = firstPos + 3 * j;
                    if (p + 2 >= (int)s.size()) break;
                    int cd = codonAt(s, p);
                    if (isStop[cd]) continue;
                    int ph = (j - k) % 3;
                    if (ph < 0) ph += 3;
                    acc += model.lo[ph][cd];
                    cnt++;
                }
                if (cnt < pr.minTrainCodons) continue;
                double mean = acc / (double)cnt;
                if (mean > best) { best = mean; bestK = k; }
            }
            if (bestK < 0 || best < pr.emKeepThresh) continue;
            kept++;
            for (int j = bestK; j < m; ++j) {
                int p = firstPos + 3 * j;
                if (p + 2 >= (int)s.size()) break;
                int cd = codonAt(s, p);
                if (isStop[cd]) continue;
                int ph = (j - bestK) % 3;
                if (ph < 0) ph += 3;
                counts[ph][cd] += 1.0;
                pool[cd] += 1.0;
            }
        }
        if (kept < 8) break;
        countsToModel(counts, pool, bgProb, pr, model);
    }
}

// Mean coding log odds per codon over the training segments (best alignment).
static double modelStrength(const std::vector<Contig>& contigs,
                            const std::vector<std::string>& rc,
                            const std::vector<Segment>& segs,
                            const bool* isStop, const Model& model) {
    double sum = 0;
    long n = 0;
    for (const Segment& sg : segs) {
        const std::string& s = sg.strand ? rc[sg.contig] : contigs[sg.contig].seq;
        int firstPos = sg.frame + 3 * sg.firstCodon;
        int m = sg.nCodons;
        if (firstPos + 3 * m > (int)s.size()) m = (int)s.size() - firstPos;
        if (m <= 0) continue;
        int cands[8];
        int nc = findStarts(s, firstPos, m, isStop, cands, 8);
        if (nc == 0) continue;
        int k = cands[0];
        double acc = 0;
        int cnt = 0;
        for (int j = k; j < m; ++j) {
            int p = firstPos + 3 * j;
            if (p + 2 >= (int)s.size()) break;
            int cd = codonAt(s, p);
            if (isStop[cd]) continue;
            int ph = (j - k) % 3;
            if (ph < 0) ph += 3;
            acc += model.lo[ph][cd];
            cnt++;
        }
        if (cnt > 0) { sum += acc; n += cnt; }
    }
    if (n == 0) return 1.0;
    return sum / (double)n;
}

// ------------------------------------------------------------- gene call ---

struct ChainEntry {
    double value;
    int    pred;      // index of the previous chain entry (-1 for none)
    int    startPos;  // start position of this gene on the strand
    int    stopPos;   // last base of the stop codon
};

struct PendingStart {
    int    slot;      // 0..8
    double cf;        // coding prefix at the start
    double pen;       // penalty prefix at the start
    double bonus;
    int    startPos;
};

struct RunMax {
    double value = -1e300;
    int    startPos = -1;
    int    pred = -1;
    bool   valid = false;
};

// Call genes on one strand sequence (0 based positions on that strand).
static void callStrand(const std::string& s,
                       const Model& model,
                       const bool* isStop,
                       const std::vector<float>& penalty,
                       const Params& pr,
                       std::vector<Gene>& genesOut) {
    int L = (int)s.size();
    if (L < 30) return;

    double cf[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    RunMax rm[9];

    std::vector<ChainEntry> chain;
    chain.reserve(L / 32 + 16);
    int bestChainIdx = -1;
    double bestChainVal = -1e300;

    std::vector<PendingStart> pending;
    pending.reserve(4096);
    size_t pendHead = 0;

    double prefMaxVal = -1e300;
    int    prefMaxIdx = -1;

    int lastStopPos[3] = {-1, -1, -1};

    // a gene whose start was cut off by the contig boundary
    for (int p = 0; p < 3 && p + 2 < L; ++p) {
        int f = p % 3;
        for (int a = 0; a < 3; ++a) {
            RunMax& r = rm[f * 3 + a];
            double v = pr.startUnknown;
            if (!r.valid || v > r.value) {
                r.value = v;
                r.startPos = p;
                r.pred = -1;
                r.valid = true;
            }
        }
    }

    for (int i = 0; i < L; ++i) {
        int f = i % 3;
        int j = i / 3;   // codon index in frame grid f

        // ---- update the coding prefix for the three alignments of grid f
        if (i + 2 < L) {
            int cd = codonAt(s, i);
            bool stop = isStop[cd];
            // the cross strand penalty is charged per base of the gene
            double pen = 0.0;
            if (!penalty.empty()) {
                for (int q = i; q <= i + 2; ++q)
                    if (q < (int)penalty.size()) pen += penalty[q];
            }
            for (int a = 0; a < 3; ++a) {
                int ph = (j - a) % 3;
                if (ph < 0) ph += 3;
                if (!stop) cf[f][a] += model.lo[ph][cd] - pen;
            }
        }

        // ---- 1. stop codon: candidate end of a gene
        if (i + 2 < L) {
            int cd = codonAt(s, i);
            if (isStop[cd]) {
                double bestVal = -1e300;
                int bestA = -1;
                for (int a = 0; a < 3; ++a) {
                    int idx = f * 3 + a;
                    if (!rm[idx].valid) continue;
                    double v = rm[idx].value + cf[f][a] + pr.stopBonus;
                    if (v > bestVal) { bestVal = v; bestA = idx; }
                }
                if (bestA >= 0) {
                    ChainEntry ce;
                    ce.value = bestVal;
                    ce.pred = rm[bestA].pred;
                    ce.startPos = rm[bestA].startPos;
                    ce.stopPos = i + 2;
                    chain.push_back(ce);
                    int idx = (int)chain.size() - 1;
                    if (bestVal > prefMaxVal) { prefMaxVal = bestVal; prefMaxIdx = idx; }
                    if (bestVal > bestChainVal) { bestChainVal = bestVal; bestChainIdx = idx; }
                }
                lastStopPos[f] = i;
                for (int a = 0; a < 3; ++a) rm[f * 3 + a] = RunMax();
            }
        }

        // ---- 2. insert pending starts whose prefix max is now final
        while (pendHead < pending.size() &&
               pending[pendHead].startPos + pr.maxOverlap <= i) {
            PendingStart ps = pending[pendHead++];
            if (ps.startPos <= lastStopPos[ps.slot / 3]) continue;  // stale segment
            RunMax& r = rm[ps.slot];
            double v = prefMaxVal + ps.bonus - ps.cf;
            if (!r.valid || v > r.value) {
                r.value = v;
                r.startPos = ps.startPos;
                r.pred = prefMaxIdx;
                r.valid = true;
            }
        }

        // ---- 3. canonical start codon: candidate start of a gene
        if (i + 2 < L) {
            int cd = codonAt(s, i);
            int st = START_TYPE[cd];
            if (st != 0) {
                double bonus;
                if (st == 1) bonus = pr.startATG;
                else if (st == 2) bonus = pr.startGTG;
                else if (st == 3) bonus = pr.startTTG;
                else bonus = pr.startAlt;
                int align = (i / 3) % 3;
                PendingStart ps;
                ps.slot = f * 3 + align;
                ps.cf = cf[f][align];
                ps.bonus = bonus;
                ps.startPos = i;
                pending.push_back(ps);
            }
        }
    }

    if (getenv("GW_TRACE")) {
        for (size_t q = 0; q < chain.size(); ++q) {
            if (chain[q].stopPos >= 1400 && chain[q].stopPos <= 1700)
                fprintf(stderr, "[trace] stop=%d start=%d val=%.2f pred=%d\n",
                        chain[q].stopPos, chain[q].startPos, chain[q].value, chain[q].pred);
        }
    }
    if (bestChainIdx < 0) return;
    // reconstruct the chain (entries are in increasing stop order)
    std::vector<Gene> genes;
    int idx = bestChainIdx;
    while (idx >= 0) {
        const ChainEntry& ce = chain[idx];
        Gene g;
        g.contig = -1;
        g.start = ce.startPos;
        g.end = ce.stopPos;
        g.strand = '+';
        g.score = ce.value - (ce.pred >= 0 ? chain[ce.pred].value : 0.0);
        g.stopType = codonAt(s, ce.stopPos - 2);
        genes.push_back(g);
        idx = ce.pred;
    }
    std::reverse(genes.begin(), genes.end());
    if (getenv("GW_CHAIN")) {
        int k = bestChainIdx;
        while (k >= 0) {
            const ChainEntry& ce = chain[k];
            fprintf(stderr, "[chain] stop=%d start=%d val=%.2f pred=%d genescore=%.2f\n",
                    ce.stopPos, ce.startPos, ce.value, ce.pred,
                    ce.value - (ce.pred >= 0 ? chain[ce.pred].value : 0.0));
            k = ce.pred;
        }
    }
    for (const Gene& g : genes) genesOut.push_back(g);
}

// ----------------------------------------------------------- background ----

// Estimate the codon background from positions that are not covered by genes.
static void estimateBackground(const std::vector<Contig>& contigs,
                               const std::vector<std::string>& rc,
                               const std::vector<std::vector<Gene>>& genesPerContig,
                               const bool* isStop,
                               const Params& pr,
                               double bgProb[64]) {
    double counts[64] = {0};
    double total = 0;
    for (size_t c = 0; c < contigs.size(); ++c) {
        for (int st = 0; st < 2; ++st) {
            const std::string& s = st ? rc[c] : contigs[c].seq;
            int L = (int)s.size();
            // mark covered positions (in strand coordinates)
            std::vector<char> covered(L, 0);
            for (const Gene& g : genesPerContig[c]) {
                if (g.strand != (st ? '-' : '+')) continue;
                int a = g.start, b = g.end;          // forward frame coordinates
                if (st) {                          // to strand coordinates
                    int na = L - 1 - g.end, nb = L - 1 - g.start;
                    a = na; b = nb;
                }
                for (int p = a; p <= b && p < L; ++p) covered[p] = 1;
            }
            for (int f = 0; f < 3; ++f) {
                for (int p = f; p + 2 < L; p += 3) {
                    if (covered[p] || covered[p + 1] || covered[p + 2]) continue;
                    int cd = codonAt(s, p);
                    counts[cd] += 1.0;
                    total += 1.0;
                }
            }
        }
    }
    if (total < 200) {
        for (int c = 0; c < 64; ++c) bgProb[c] = 1.0 / 64.0;
        return;
    }
    for (int c = 0; c < 64; ++c)
        bgProb[c] = (counts[c] + pr.alphaBg / 64.0) / (total + pr.alphaBg);
}

// ------------------------------------------------------------ clustering ---

struct Clusterer {
    std::vector<int> assign;   // contig -> cluster
    int nClusters = 1;
};

static void computeFeatures(const std::vector<Contig>& contigs,
                            const std::vector<std::string>& rc,
                            std::vector<std::vector<double>>& feats) {
    // 16 dinucleotide frequencies of the forward strand
    feats.assign(contigs.size(), std::vector<double>(16, 0.0));
    for (size_t c = 0; c < contigs.size(); ++c) {
        const std::string& s = contigs[c].seq;
        double cnt[16] = {0};
        double tot = 0;
        for (size_t i = 0; i + 1 < s.size(); ++i) {
            int a = baseIdx(s[i]), b = baseIdx(s[i + 1]);
            cnt[a * 4 + b] += 1;
            tot += 1;
        }
        if (tot < 1) tot = 1;
        for (int k = 0; k < 16; ++k) feats[c][k] = cnt[k] / tot;
    }
    (void)rc;
}

static void kmeans(const std::vector<std::vector<double>>& feats, int k,
                   std::vector<int>& assign, std::vector<std::vector<double>>& cent) {
    int n = (int)feats.size();
    assign.assign(n, 0);
    cent.assign(k, std::vector<double>(16, 0.0));
    if (n == 0) return;
    if (k > n) k = n;
    // deterministic seeding: first centroid = point 0, others = farthest points
    cent[0] = feats[0];
    for (int c = 1; c < k; ++c) {
        int best = 0;
        double bestD = -1;
        for (int i = 0; i < n; ++i) {
            double d = 0;
            for (int t = 0; t < 16; ++t) {
                double x = feats[i][t] - cent[c - 1][t];
                d += x * x;
            }
            if (d > bestD) { bestD = d; best = i; }
        }
        cent[c] = feats[best];
    }
    for (int iter = 0; iter < 25; ++iter) {
        bool changed = false;
        for (int i = 0; i < n; ++i) {
            int bk = 0;
            double bd = 1e300;
            for (int c = 0; c < k; ++c) {
                double d = 0;
                for (int t = 0; t < 16; ++t) {
                    double x = feats[i][t] - cent[c][t];
                    d += x * x;
                }
                if (d < bd) { bd = d; bk = c; }
            }
            if (assign[i] != bk) { assign[i] = bk; changed = true; }
        }
        std::vector<std::vector<double>> sum(k, std::vector<double>(16, 0.0));
        std::vector<int> cnt(k, 0);
        for (int i = 0; i < n; ++i) {
            cnt[assign[i]]++;
            for (int t = 0; t < 16; ++t) sum[assign[i]][t] += feats[i][t];
        }
        for (int c = 0; c < k; ++c) {
            if (!cnt[c]) continue;
            for (int t = 0; t < 16; ++t) cent[c][t] = sum[c][t] / cnt[c];
        }
        if (!changed) break;
    }
}

// ------------------------------------------------------------- main flow ---

// Call both strands of one contig with optional cross-strand penalties.
static void callContig(const Contig& ct, const std::string& rcSeq,
                       const Model& model, const bool* isStop, const Params& pr,
                       const std::vector<float>& penFwd,
                       const std::vector<float>& penRev,
                       std::vector<Gene>& out) {
    int L = (int)ct.seq.size();
    std::vector<Gene> genes;
    std::vector<float> empty;
    callStrand(ct.seq, model, isStop, penFwd, pr, genes);
    std::vector<Gene> genesR;
    callStrand(rcSeq, model, isStop, penRev, pr, genesR);
    for (Gene g : genesR) {
        g.contig = 0;
        g.strand = '-';
        int a = L - 1 - g.end;
        int b = L - 1 - g.start;
        g.start = a;
        g.end = b;
        genes.push_back(g);
    }
    out.swap(genes);
}

// One training/calling unit: a group of contigs sharing a model.
struct Cluster {
    std::vector<int> contigs;
    std::vector<Segment> segs;
    Model model;
    bool isStop[64];
};

static void trainAndCall(const std::vector<Contig>& contigs,
                         const std::vector<std::string>& rc,
                         const std::vector<int>& cidx,
                         const bool* isStop, const Params& pr,
                         Model& model,
                         std::vector<std::vector<Gene>>& genesPerContig) {
    std::vector<Segment> segs;
    collectSegments(contigs, rc, isStop, pr.minTrainCodons, segs);
    std::vector<Segment> csegs;
    for (const Segment& s : segs) {
        bool in = false;
        for (int c : cidx) if (c == s.contig) { in = true; break; }
        if (in) csegs.push_back(s);
    }
    double bgProb[64];
    for (int c = 0; c < 64; ++c) bgProb[c] = 1.0 / 64.0;
    trainModel(contigs, rc, csegs, isStop, bgProb, pr, model);
    std::vector<std::vector<float>> penF(contigs.size()), penR(contigs.size());
    for (int ci : cidx) {
        penF[ci].assign(contigs[ci].seq.size(), 0.0f);
        penR[ci].assign(contigs[ci].seq.size(), 0.0f);
        std::vector<Gene> gg;
        callContig(contigs[ci], rc[ci], model, isStop, pr, penF[ci], penR[ci], gg);
        for (Gene& g : gg) g.contig = ci;
        genesPerContig[ci] = gg;
    }
    double bg2[64];
    estimateBackground(contigs, rc, genesPerContig, isStop, pr, bg2);
    trainModel(contigs, rc, csegs, isStop, bg2, pr, model);
    // normalise the model so that a coding codon is worth one unit
    double strength = modelStrength(contigs, rc, csegs, isStop, model);
    if (getenv("GW_DEBUG")) fprintf(stderr, "[gw] model strength %.4f\n", strength);
    if (strength > 1e-6) {
        double sc = 1.0 / strength;
        for (int p = 0; p < 3; ++p)
            for (int c = 0; c < 64; ++c) model.lo[p][c] *= sc;
    }
    for (int ci : cidx) {
        std::vector<Gene> gg;
        callContig(contigs[ci], rc[ci], model, isStop, pr, penF[ci], penR[ci], gg);
        for (Gene& g : gg) g.contig = ci;
        genesPerContig[ci] = gg;
    }
}

// Resolve competition between the two strands: genes that overlap a gene of
// the other strand pay a penalty for every doubly covered base.
// Per position coding log odds of the better frame, per strand.
static void strandLogOdds(const std::string& s, const Model& model,
                          std::vector<float>& out) {
    int L = (int)s.size();
    out.assign(L, 0.0f);
    for (int f = 0; f < 3; ++f) {
        for (int p = f; p + 2 < L; p += 3) {
            int j = p / 3;
            int cd = codonAt(s, p);
            double best = -1e300;
            for (int a = 0; a < 3; ++a) {
                int ph = (j - a) % 3;
                if (ph < 0) ph += 3;
                best = std::max(best, model.lo[ph][cd]);
            }
            for (int d = 0; d < 3; ++d)
                if (p + d < L && best > out[p + d]) out[p + d] = (float)best;
        }
    }
}

// Resolve competition between the two strands: at every position the strand
// with the better coding evidence wins, the other one pays the difference.
static void compete(const std::vector<Contig>& contigs,
                    const std::vector<std::string>& rc,
                    const std::vector<int>& cidx,
                    const Model& model, const bool* isStop, const Params& pr,
                    std::vector<std::vector<Gene>>& genesPerContig) {
    if (pr.competeLambda <= 0) return;
    for (int round = 0; round < pr.competeRounds; ++round) {
        for (int ci : cidx) {
            int L = (int)contigs[ci].seq.size();
            std::vector<float> loF, loR;
            strandLogOdds(contigs[ci].seq, model, loF);
            strandLogOdds(rc[ci], model, loR);
            std::vector<float> penF(L, 0.0f), penR(L, 0.0f);
            for (int p = 0; p < L; ++p) {
                float a = loF[p], b = loR[p];
                if (a > b) penR[p] = (float)pr.competeLambda * (a - b);
                else penF[p] = (float)pr.competeLambda * (b - a);
            }
            std::vector<Gene> gg;
            callContig(contigs[ci], rc[ci], model, isStop, pr, penF, penR, gg);
            for (Gene& g : gg) g.contig = ci;
            genesPerContig[ci] = gg;
        }
    }
}
// --------------------------------------------------------- genetic code ---
//
// A stop codon that does not really terminate a gene is followed, in the
// same reading frame, by more coding sequence.  For every predicted gene we
// measure the coding evidence (best of the three phase alignments) of the
// codons that follow the stop codon.  When a stop type is reassigned the
// genes that end with it are cut in the middle of a coding region and their
// continuation scores much better than the continuation of a real stop.
// The comparison is therefore made against the other stop types of the same
// organism, which supplies its own background.

struct StopContext {
    double sum[3];   // per stop type (TAA, TAG, TGA)
    int    n[3];
};

static void stopContext(const std::vector<Contig>& contigs,
                        const std::vector<std::string>& rc,
                        const std::vector<int>& cidx,
                        const std::vector<std::vector<Gene>>& genesPerContig,
                        const Model& model, int win, StopContext& out) {
    const int stdStops[3] = {CODON[3][0][0], CODON[3][0][2], CODON[3][2][0]};
    memset(out.sum, 0, sizeof(out.sum));
    memset(out.n, 0, sizeof(out.n));
    for (int ci : cidx) {
        int L = (int)contigs[ci].seq.size();
        for (const Gene& g : genesPerContig[ci]) {
            int t = -1;
            for (int i = 0; i < 3; ++i) if (g.stopType == stdStops[i]) t = i;
            if (t < 0) continue;
            const std::string& s = (g.strand == '+') ? contigs[ci].seq : rc[ci];
            int a, b;                       // strand coordinates of the gene
            if (g.strand == '+') { a = g.start; b = g.end; }
            else { a = L - 1 - g.end; b = L - 1 - g.start; }
            int p = b + 1;                 // first base after the stop codon
            double acc = 0;
            int cnt = 0;
            for (int k = 0; k < win; ++k) {
                if (p + 2 >= L) break;
                int cd = codonAt(s, p);
                if (cd < 64) {
                    double best = -1e300;
                    for (int q = 0; q < 3; ++q) best = std::max(best, model.lo[q][cd]);
                    acc += best;
                    cnt++;
                }
                p += 3;
            }
            if (cnt < win / 2) continue;
            out.sum[t] += acc / cnt;
            out.n[t]++;
        }
    }
}

// Decide which of the three stop codons really terminate a gene.
static void chooseCode(const std::vector<Contig>& contigs,
                       const std::vector<std::string>& rc,
                       const std::vector<int>& cidx,
                       const std::vector<std::vector<Gene>>& genesPerContig,
                       const Model& model, const Params& pr, bool isStop[64]) {
    const int stdStops[3] = {CODON[3][0][0], CODON[3][0][2], CODON[3][2][0]};
    StopContext sc;
    stopContext(contigs, rc, cidx, genesPerContig, model, pr.codeWin, sc);
    int nTot = sc.n[0] + sc.n[1] + sc.n[2];
    for (int t = 0; t < 3; ++t) {
        double mean = sc.n[t] ? sc.sum[t] / sc.n[t] : 0.0;
        fprintf(stderr, "[gw] stop %d: n=%d mean_cont=%.3f\n", t, sc.n[t], mean);
    }
    if (nTot < 20) {
        fprintf(stderr, "[gw] code: too few genes, keeping the standard code\n");
        return;
    }
    for (int t = 0; t < 3; ++t) {
        if (sc.n[t] < pr.codeMinStops) continue;
        // the other stop types of this organism provide the background
        int nOther = 0;
        double sumOther = 0;
        for (int u = 0; u < 3; ++u) {
            if (u == t) continue;
            nOther += sc.n[u];
            sumOther += sc.sum[u];
        }
        if (nOther < pr.codeMinStops) continue;
        double mean = sc.sum[t] / sc.n[t];
        double ref = sumOther / nOther;
        if (mean - ref > pr.codeReassignDelta) {
            isStop[stdStops[t]] = false;
            fprintf(stderr, "[gw] code: stop type %d reassigned (%.2f vs %.2f)\n", t, mean, ref);
        }
    }
}

int main(int argc, char** argv) {
    initTables();
    if (argc < 3) {
        fprintf(stderr, "usage: %s <genome.fna> <out.gff3> [threads]\n", argv[0]);
        return 1;
    }
    std::string inPath = argv[1];
    std::string outPath = argv[2];
    Params pr;
    struct EnvD { const char* n; double* v; };
    EnvD envs[] = {
        {"GW_STARTATG", &pr.startATG}, {"GW_STARTGTG", &pr.startGTG},
        {"GW_STARTTTG", &pr.startTTG}, {"GW_STARTALT", &pr.startAlt},
        {"GW_STARTUNK", &pr.startUnknown}, {"GW_STOPBONUS", &pr.stopBonus},
        {"GW_LAMBDA", &pr.competeLambda}, {"GW_ALPHAPHASE", &pr.alphaPhase},
        {"GW_ALPHAPOOL", &pr.alphaPool}, {"GW_ALPHABG", &pr.alphaBg},
        {"GW_POSTTHRESH", &pr.codePostThresh}, {"GW_CODEFRAC", &pr.codeFrac},
        {"GW_EMKEEP", &pr.emKeepThresh},
    };
    for (const EnvD& e : envs) {
        const char* v = getenv(e.n);
        if (v) *e.v = atof(v);
    }
    if (getenv("GW_MINLEN")) pr.minLen = atoi(getenv("GW_MINLEN"));
    if (getenv("GW_MAXOV")) pr.maxOverlap = atoi(getenv("GW_MAXOV"));
    if (getenv("GW_ROUNDS")) pr.competeRounds = atoi(getenv("GW_ROUNDS"));
    if (getenv("GW_MINSEG")) pr.minTrainCodons = atoi(getenv("GW_MINSEG"));
    if (argc >= 4) pr.threads = atoi(argv[3]);
    if (pr.threads < 1) pr.threads = 1;

    std::vector<Contig> contigs;
    if (!readFasta(inPath, contigs)) {
        fprintf(stderr, "cannot read %s\n", inPath.c_str());
        return 1;
    }
    size_t total = 0;
    for (const Contig& c : contigs) total += c.seq.size();
    fprintf(stderr, "[gw] %zu contigs, %zu bases\n", contigs.size(), total);

    std::vector<std::string> rc(contigs.size());
    for (size_t c = 0; c < contigs.size(); ++c) rc[c] = revComp(contigs[c].seq);

    // ---- 1. stop codon set: start with the standard code
    int forcedMask = -1;
    if (getenv("GW_MASK")) forcedMask = atoi(getenv("GW_MASK"));

    // ---- 2. clustering of contigs (mixed input)
    std::vector<std::vector<double>> feats;
    computeFeatures(contigs, rc, feats);
    int nClusters = 1;
    std::vector<int> assign(contigs.size(), 0);
    std::vector<std::vector<double>> cent;
    if (contigs.size() >= 24 && total >= 400000) {
        int kmax = std::min((int)pr.clustersMax, (int)contigs.size() / 8);
        if (kmax >= 2) {
            std::vector<std::vector<double>> sub;
            int step = std::max(1, (int)contigs.size() / 1500);
            for (size_t i = 0; i < contigs.size(); i += step) sub.push_back(feats[i]);
            double bestSil = -2;
            for (int k = 2; k <= kmax; ++k) {
                std::vector<int> a;
                std::vector<std::vector<double>> c2;
                kmeans(sub, k, a, c2);
                double sil = 0;
                int ns = (int)sub.size();
                for (int i = 0; i < ns; ++i) {
                    double sumA = 0, sumB = 1e300;
                    int cntA = 0;
                    for (int j = 0; j < ns; ++j) {
                        if (i == j) continue;
                        double d = 0;
                        for (int t = 0; t < 16; ++t) {
                            double x = sub[i][t] - sub[j][t];
                            d += x * x;
                        }
                        d = sqrt(d);
                        if (a[i] == a[j]) { sumA += d; cntA++; }
                        else sumB = std::min(sumB, d);
                    }
                    if (cntA == 0) continue;
                    double ai = sumA / cntA;
                    double bi = sumB;
                    if (bi < 1e299) sil += (bi - ai) / std::max(ai, bi);
                }
                sil /= std::max(1, ns);
                if (sil > bestSil) { bestSil = sil; nClusters = k; }
            }
            if (bestSil < 0.10) nClusters = 1;
        }
        kmeans(feats, nClusters, assign, cent);
    }
    fprintf(stderr, "[gw] %d clusters\n", nClusters);

    // ---- 3. train a model per cluster and call the genes
    std::vector<std::vector<Gene>> genesPerContig(contigs.size());
    std::vector<Cluster> clusters(nClusters);
    for (int cl = 0; cl < nClusters; ++cl) {
        std::vector<int> cidx;
        for (size_t c = 0; c < contigs.size(); ++c) if (assign[c] == cl) cidx.push_back((int)c);
        clusters[cl].contigs = cidx;
        for (int c = 0; c < 64; ++c) clusters[cl].isStop[c] = IS_STOP_STD[c];
        trainAndCall(contigs, rc, cidx, clusters[cl].isStop, pr, clusters[cl].model, genesPerContig);
        fprintf(stderr, "[gw] cluster %d: %zu contigs\n", cl, cidx.size());
    }

    if (getenv("GW_DEBUG")) {
        for (int cl = 0; cl < nClusters; ++cl) {
            fprintf(stderr, "model %d:\n", cl);
            for (int pp = 0; pp < 3; ++pp) {
                fprintf(stderr, " phase %d:", pp);
                for (int c = 0; c < 64; ++c) fprintf(stderr, " %.2f", clusters[cl].model.lo[pp][c]);
                fprintf(stderr, "\n");
            }
        }
    }
    // ---- 4. genetic code sniffing
    // ---- 4. genetic code: decide per cluster which stops really terminate
    {
        for (int cl = 0; cl < nClusters; ++cl) {
            if (forcedMask >= 0) {
                for (int c = 0; c < 64; ++c) clusters[cl].isStop[c] = false;
                const int stdStops[3] = {CODON[3][0][0], CODON[3][0][2], CODON[3][2][0]};
                for (int t = 0; t < 3; ++t)
                    if (forcedMask & (1 << t)) clusters[cl].isStop[stdStops[t]] = true;
            } else {
                chooseCode(contigs, rc, clusters[cl].contigs, genesPerContig,
                           clusters[cl].model, pr, clusters[cl].isStop);
            }
            bool changed = false;
            for (int c = 0; c < 64; ++c)
                if (clusters[cl].isStop[c] != IS_STOP_STD[c]) changed = true;
            fprintf(stderr, "[gw] cluster %d code changed=%d TAA=%d TAG=%d TGA=%d\n", cl,
                    (int)changed, (int)clusters[cl].isStop[CODON[3][0][0]],
                    (int)clusters[cl].isStop[CODON[3][0][2]],
                    (int)clusters[cl].isStop[CODON[3][2][0]]);
            if (changed) {
                trainAndCall(contigs, rc, clusters[cl].contigs, clusters[cl].isStop, pr,
                             clusters[cl].model, genesPerContig);
                // a second look with the new model, in case a second stop
                // codon is reassigned as well
                bool isStop2[64];
                for (int c = 0; c < 64; ++c) isStop2[c] = clusters[cl].isStop[c];
                chooseCode(contigs, rc, clusters[cl].contigs, genesPerContig,
                           clusters[cl].model, pr, isStop2);
                bool changed2 = false;
                for (int c = 0; c < 64; ++c)
                    if (isStop2[c] != clusters[cl].isStop[c]) changed2 = true;
                if (changed2) {
                    for (int c = 0; c < 64; ++c) clusters[cl].isStop[c] = isStop2[c];
                    trainAndCall(contigs, rc, clusters[cl].contigs, clusters[cl].isStop, pr,
                                 clusters[cl].model, genesPerContig);
                }
            }
        }
    }

    // ---- 5. cross strand competition
    for (int cl = 0; cl < nClusters; ++cl)
        compete(contigs, rc, clusters[cl].contigs, clusters[cl].model, clusters[cl].isStop,
                pr, genesPerContig);

    if (getenv("GW_CODESTAT")) {
        int nst[3] = {0, 0, 0};
        int nTot = 0;
        double lenSum = 0;
        const int stdStops[3] = {CODON[3][0][0], CODON[3][0][2], CODON[3][2][0]};
        for (size_t c = 0; c < contigs.size(); ++c) {
            for (const Gene& g : genesPerContig[c]) {
                for (int t = 0; t < 3; ++t) if (g.stopType == stdStops[t]) nst[t]++;
                nTot++;
                lenSum += g.end - g.start + 1;
            }
        }
        fprintf(stderr, "[gw] codestat genes=%d TAA=%d TAG=%d TGA=%d meanlen=%.0f\n",
                nTot, nst[0], nst[1], nst[2], nTot ? lenSum / nTot : 0.0);
    }

    // ---- 6. write the output
    {
        std::ofstream out(outPath);
        out << "##gff-version 3\n";
        int id = 1;
        for (size_t c = 0; c < contigs.size(); ++c) {
            std::vector<Gene> genes = genesPerContig[c];
            std::sort(genes.begin(), genes.end(), [](const Gene& a, const Gene& b) {
                if (a.start != b.start) return a.start < b.start;
                return a.end < b.end;
            });
            for (const Gene& g : genes) {
                int len = g.end - g.start + 1;
                if (len < pr.minLen) continue;
                if (len % 3 != 0) continue;
                if (g.start < 0 || g.end >= (int)contigs[c].seq.size()) continue;
                char buf[512];
                snprintf(buf, sizeof(buf), "%s\tGeneWeaver\tCDS\t%d\t%d\t%.3f\t%c\t0\tID=g%06d",
                         contigs[c].name.c_str(), g.start + 1, g.end + 1, g.score, g.strand, id++);
                out << buf << "\n";
            }
        }
    }
    return 0;
}
