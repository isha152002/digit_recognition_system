

#define _CRT_SECURE_NO_WARNINGS

#include "stdafx.h"
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <cmath>
#include <cstring>
#include <cstdlib>
#include <ctime>
#include <algorithm>
#include <direct.h> // _mkdir
#include <io.h>     // _access
#include <windows.h> // live recording APIs
#include <mmsystem.h> // waveIn* declarations
#pragma comment(lib, "winmm.lib") // link WinMM (resolves waveInOpen, waveInStart, etc.)

using namespace std;

// -------------------- CONFIG --------------------
#define ROLL "254101018"
#define LANG "E"
#define TOTAL_DIGITS 10
#define UTTERANCES_PER_DIGIT 40
#define TRAIN_PER_DIGIT 30
#define TEST_PER_DIGIT 10

#define FRAME_SIZE 320
#define P 12
#define CB_SIZE 32
#define M CB_SIZE
#define N 5
#define MAX_FRAMES_PER_REC 200
#define MAX_RECORDINGS (TOTAL_DIGITS * UTTERANCES_PER_DIGIT)
#define LIMIT 5000
#define CONVERGE_ITERS 100
#define MIN_THRESHOLD 1e-30L

const double tokhuraWgt[P] = {1.0,3.0,7.0,13.0,19.0,22.0,25.0,33.0,42.0,50.0,56.0,61.0};
const long double PI_CONST = 3.142857142857L;

// -------------------- GLOBALS --------------------
struct Recording {
    string filename;
    vector<int> samples; // raw samples (int)
    vector< vector<long double> > frames; // frames, each FRAME_SIZE long
    // cis: vector of vectors, each inner vector has size P+1, indices 0..P (we use 1..P)
    vector< vector<long double> > cis;
};

vector<Recording> recordings; // up to 400 recordings

// codebook
long double codebook[CB_SIZE][P];

// averaged HMM params
long double avgA[TOTAL_DIGITS][N+1][N+1];
long double avgB[TOTAL_DIGITS][N+1][M+1];
long double avgPI[TOTAL_DIGITS][N+1];

int Oseq[MAX_FRAMES_PER_REC+5];
int seqLenArr[MAX_RECORDINGS+5];

long double silenceEnergy = 0.0L;

// Global alpha/beta/gamma/xi to avoid heavy local allocations and re-use memory
vector< vector<long double> > g_alpha;
vector< vector<long double> > g_beta;
vector< vector<long double> > g_gamma;
vector< vector< vector<long double> > > g_xi;

// utilities
void ensure_dir(const string &d) {
    if (_access(d.c_str(), 0) != 0) {
        _mkdir(d.c_str());
    }
}
string make_input_name(int digit, int idx) {
    char buf[256];
    sprintf(buf, "%s_%s_%d_%d.txt", ROLL, LANG, digit, idx);
    string s = "./INPUT/";
    s += buf;
    return s;
}

// -------------------- SIGNAL & FEATURE FUNCTIONS --------------------

// read sample file into rec.samples
bool read_sample_file(const string &fname, Recording &rec) {
    ifstream fin(fname.c_str());
    if (!fin.is_open()) return false;
    rec.samples.clear();
    string line;
    while (getline(fin, line)) {
        if (line.size() == 0) continue;
        if (isalpha((unsigned char)line[0])) continue;
        stringstream ss(line);
        long val;
        if (!(ss >> val)) continue;
        rec.samples.push_back((int)val);
    }
    fin.close();
    return rec.samples.size() > 0;
}

// comparator for sorting blocks by energy
static bool blocks_energy_cmp(const pair<long double, vector<long double> > &a,
                              const pair<long double, vector<long double> > &b) {
    return a.first < b.first;
}

// compute DC shift and silenceEnergy; silenceSamples returned
long double compute_dc_shift_and_silence_energy(vector<long double> &silenceSamples) {
    vector< pair<long double, vector<long double> > > blocks;
    for (size_t r = 0; r < recordings.size(); ++r) {
        vector<int> &samps = recordings[r].samples;
        if (samps.size() < 100) continue;
        size_t limit = samps.size();
        if (limit > 50000) limit = 50000;
        for (size_t i = 0; i + 100 <= limit; i += 100) {
            long double e = 0;
            vector<long double> block;
            block.reserve(100);
            for (int k = 0; k < 100; ++k) {
                long double v = (long double)samps[i + k];
                e += v * v;
                block.push_back(v);
            }
            blocks.push_back(make_pair(e, block));
        }
    }

    if (blocks.empty()) {
        long double sum = 0;
        long long cnt = 0;
        for (size_t r = 0; r < recordings.size(); ++r) {
            for (size_t i = 0; i < recordings[r].samples.size(); ++i) {
                sum += (long double)recordings[r].samples[i];
                ++cnt;
            }
        }
        long double dc = (cnt == 0 ? 0.0L : sum / cnt);
        silenceSamples.clear();
        silenceEnergy = 0.0L;
        return dc;
    }

    sort(blocks.begin(), blocks.end(), blocks_energy_cmp);

    silenceSamples.clear();
    int take = (int)blocks.size();
    if (take > 8) take = 8;
    for (int i = 0; i < take; ++i) {
        vector<long double> &vec = blocks[i].second;
        for (size_t k = 0; k < vec.size(); ++k) {
            silenceSamples.push_back(vec[k]);
        }
    }

    long double sum = 0.0L;
    for (size_t i = 0; i < silenceSamples.size(); ++i) sum += silenceSamples[i];
    long double dc = silenceSamples.empty() ? 0.0L : (sum / (long double)silenceSamples.size());

    long double sumEnergy = 0.0L;
    for (int i = 0; i < take; ++i) sumEnergy += blocks[i].first;
    silenceEnergy = (take == 0 ? 0.0L : (sumEnergy / (long double)take));

    return dc;
}

// nFactor
long double compute_nfactor(const Recording &rec) {
    long double mx = 1;
    for (size_t i = 0; i < rec.samples.size(); ++i) {
        long double v = fabsl((long double)rec.samples[i]);
        if (v > mx) mx = v;
    }
    if (mx == 0) return 1.0L;
    return (long double)LIMIT / mx;
}

// Hamming (use long double math)
void apply_hamming(long double frame[]) {
    for (int n = 0; n < FRAME_SIZE; ++n) {
        long double w = 0.54L - 0.46L * cosl(2.0L * PI_CONST * n / (FRAME_SIZE - 1));
        frame[n] *= w;
    }
}

// calc Ri
void calc_Ri(long double *frame, long double Ri[]) {
    for (int m = 0; m <= P; ++m) {
        long double s = 0;
        for (int k = 0; k < FRAME_SIZE - m; ++k) s += frame[k] * frame[k + m];
        Ri[m] = s;
    }
}

// Durbin
void durbin(const long double RiArr[], long double AiArr[]) {
    long double alpha[P+1][P+1];
    long double E[P+1];
    long double K[P+1];
    memset(alpha, 0, sizeof(alpha));
    memset(E, 0, sizeof(E));
    memset(K, 0, sizeof(K));
    E[0] = RiArr[0];
    if (E[0] == 0) E[0] = 1e-8L;
    for (int i = 1; i <= P; ++i) {
        long double sum = 0;
        for (int j = 1; j <= i-1; ++j) sum += alpha[i-1][j] * RiArr[i-j];
        K[i] = (RiArr[i] - sum) / E[i-1];
        alpha[i][i] = K[i];
        for (int j = 1; j <= i-1; ++j) alpha[i][j] = alpha[i-1][j] - K[i] * alpha[i-1][i-j];
        E[i] = (1 - K[i]*K[i]) * E[i-1];
        if (E[i] <= 0) E[i] = 1e-8L;
    }
    for (int i = 1; i <= P; ++i) AiArr[i] = alpha[P][i];
}

// calc Ci
void calc_Ci(const long double AiArr[], long double CiArr[]) {
    CiArr[0] = 0;
    for (int m = 1; m <= P; ++m) {
        long double sum = 0;
        for (int k = 1; k <= m-1; ++k) sum += ((long double)k / (long double)m) * CiArr[k] * AiArr[m-k];
        CiArr[m] = AiArr[m] + sum;
    }
}

void apply_raised_sine(long double CiArr[]) {
    for (int m = 1; m <= P; ++m) {
        long double w = (P/2.0L) * sinl(PI_CONST * m / (long double)P);
        CiArr[m] *= w;
    }
}

// tokhura distance
long double tokhura_distance(const long double a[], const long double b[]) {
    long double d = 0;
    for (int i = 1; i <= P; ++i) {
        long double diff = a[i] - b[i-1];
        d += (long double)tokhuraWgt[i-1] * diff * diff;
    }
    return d;
}

// -------------------- CODEBOOK --------------------

void init_codebook_random(const vector< vector<long double> > &universe) {
    srand((unsigned)time(NULL));
    int U = (int)universe.size();
    for (int k = 0; k < CB_SIZE; ++k) {
        int idx = rand() % U;
        for (int p = 0; p < P; ++p) codebook[k][p] = universe[idx][p+1];
    }
}

void assign_and_update_codebook(const vector< vector<long double> > &universe) {
    int U = (int)universe.size();
    vector<int> assign(U, 0);
    bool changed = true;
    int iterations = 0;
    while (changed && iterations < 200) {
        changed = false;
        ++iterations;
        // assignment
        for (int u = 0; u < U; ++u) {
            long double best = 1e300L; int bestk = 0;
            for (int k = 0; k < CB_SIZE; ++k) {
                long double d = 0;
                for (int p = 1; p <= P; ++p) {
                    long double diff = universe[u][p] - codebook[k][p-1];
                    d += (long double)tokhuraWgt[p-1] * diff * diff;
                }
                if (d < best) { best = d; bestk = k; }
            }
            if (assign[u] != bestk) { assign[u] = bestk; changed = true; }
        }
        // update centroids
        vector< vector<long double> > sumv(CB_SIZE, vector<long double>(P, 0.0L));
        vector<int> cnt(CB_SIZE, 0);
        for (int u = 0; u < U; ++u) {
            int k = assign[u];
            cnt[k]++;
            for (int p = 1; p <= P; ++p) sumv[k][p-1] += universe[u][p];
        }
        for (int k = 0; k < CB_SIZE; ++k) {
            if (cnt[k] > 0) {
                for (int p = 0; p < P; ++p) codebook[k][p] = sumv[k][p] / cnt[k];
            }
        }
    }
}

void build_codebook(const vector< vector<long double> > &universe) {
    init_codebook_random(universe);
    assign_and_update_codebook(universe);
    ensure_dir("MODELS");
    ofstream out("MODELS/my_codebook.txt");
    for (int k = 0; k < CB_SIZE; ++k) {
        for (int p = 0; p < P; ++p) {
            out << scientific << codebook[k][p] << (p+1 < P ? ' ' : '\n');
        }
    }
    out.close();
    cout << "Codebook built and saved to MODELS/my_codebook.txt\n";
}

// -------------------- OBS SEQUENCE GENERATION --------------------

void process_recording(Recording &rec, const vector<long double> &silenceSamples) {
    if (rec.samples.empty()) return;
    long double nFactor = compute_nfactor(rec);
    vector<long double> steady;
    steady.reserve(rec.samples.size());
    long double dc = 0;
    if (!silenceSamples.empty()) {
        long double sum = 0;
        for (size_t i = 0; i < silenceSamples.size(); ++i) sum += silenceSamples[i];
        dc = sum / (long double)silenceSamples.size();
    }
    for (size_t i = 0; i < rec.samples.size(); ++i) {
        long double v = (long double)rec.samples[i];
        long double norm = floorl((v - dc) * nFactor);
        steady.push_back(norm);
    }
    // energies in non-overlapping 100-sample blocks
    vector<long double> energies;
    long double eacc = 0;
    int cnt = 0;
    for (size_t i = 0; i < steady.size(); ++i) {
        eacc += steady[i] * steady[i];
        ++cnt;
        if (cnt == 100) { energies.push_back(eacc); eacc = 0; cnt = 0; }
    }
    if (cnt > 0) energies.push_back(eacc);
    long double minE = 1e300L;
    for (size_t i = 0; i < energies.size(); ++i) {
        long double ee = energies[i];
        if (ee < minE) minE = ee;
    }
    if (minE > 1e200L) minE = 0;
    int startMarker = 0;
    int endMarker = (int)steady.size() - 1;
    long double multiplier = 3.0L;
    for (size_t b = 0; b + 4 < energies.size(); ++b) {
        if (energies[b+1] > multiplier*minE && energies[b+2] > multiplier*minE &&
            energies[b+3] > multiplier*minE && energies[b+4] > multiplier*minE) {
            startMarker = (int)(b * 100);
            size_t be = b + 5;
            for (; be + 4 < energies.size(); ++be) {
                if (!(energies[be+1] > multiplier*minE && energies[be+2] > multiplier*minE &&
                      energies[be+3] > multiplier*minE && energies[be+4] > multiplier*minE)) break;
            }
            endMarker = (int)min((size_t)steady.size() - 1, be * 100);
            break;
        }
    }
    if (endMarker - startMarker < 320) { startMarker = 0; endMarker = (int)steady.size() - 1; }
    vector<long double> trimmed;
    for (int i = startMarker; i <= endMarker && i < (int)steady.size(); ++i) trimmed.push_back(steady[i]);

    // framing
    rec.frames.clear();
    for (size_t i = 0; i + FRAME_SIZE <= trimmed.size(); i += FRAME_SIZE) {
        vector<long double> frame(FRAME_SIZE);
        for (int j = 0; j < FRAME_SIZE; ++j) frame[j] = trimmed[i + j];
        // apply hamming
        long double tmp[FRAME_SIZE];
        for (int j = 0; j < FRAME_SIZE; ++j) tmp[j] = frame[j];
        apply_hamming(tmp);
        for (int j = 0; j < FRAME_SIZE; ++j) frame[j] = tmp[j];
        rec.frames.push_back(frame);
    }

    // compute Ci per frame
    rec.cis.clear();
    for (size_t f = 0; f < rec.frames.size(); ++f) {
        long double RiArr[P+1];
        calc_Ri((long double*)&rec.frames[f][0], RiArr);
        long double AiArr[P+1];
        for (int i = 0; i <= P; ++i) AiArr[i] = 0;
        durbin(RiArr, AiArr);
        vector<long double> CiArr(P+1, 0.0L);
        calc_Ci(AiArr, &CiArr[0]);
        apply_raised_sine(&CiArr[0]);
        rec.cis.push_back(CiArr);
    }
}

void map_frames_to_indices_and_write_seq() {
    ensure_dir("MODELS");
    ofstream seqf("MODELS/seq.txt");
    ofstream lenf("MODELS/seqLen.txt");
    if (!seqf.is_open() || !lenf.is_open()) {
        cerr << "Failed to open MODELS/seq files for writing\n";
        return;
    }
    for (size_t r = 0; r < recordings.size(); ++r) {
        Recording &rec = recordings[r];
        int frames = (int)rec.cis.size();
        if (frames == 0) frames = 1;
        lenf << frames << "\n";
        for (int f = 0; f < frames; ++f) {
            int bestk = 0;
            long double bestd = 1e300L;
            vector<long double> CiArr(P+1, 0.0L);
            if (f < (int)rec.cis.size()) CiArr = rec.cis[f];
            for (int k = 0; k < CB_SIZE; ++k) {
                long double d = 0;
                for (int p = 1; p <= P; ++p) {
                    long double diff = CiArr[p] - codebook[k][p-1];
                    d += (long double)tokhuraWgt[p-1] * diff * diff;
                }
                if (d < bestd) { bestd = d; bestk = k; }
            }
            int obsidx = bestk + 1;
            seqf << obsidx << (f+1 < frames ? ' ' : '\n');
        }
    }
    seqf.close();
    lenf.close();
    cout << "Wrote MODELS/seq.txt and MODELS/seqLen.txt\n";
}

// -------------------- HMM TRAINING (Baum-Welch + Viterbi iteration) --------------------

struct HMM {
    int Nstates; int Mobs;
    vector< vector<long double> > A; // 1..Nstates
    vector< vector<long double> > B; // 1..Nstates x 1..Mobs
    vector<long double> Pi; // 1..Nstates
    HMM(int nStates = 0, int mSymbols = 0) : Nstates(nStates), Mobs(mSymbols) {
        A.assign(nStates + 1, vector<long double>(nStates + 1, 0.0L));
        B.assign(nStates + 1, vector<long double>(mSymbols + 1, 0.0L));
        Pi.assign(nStates + 1, 0.0L);
    }
};

// Helper: ensure row stochasticity for vector<long double>
void make_row_stochastic(vector<long double> &row) {
    long double sum = 0.0L;
    for (size_t i = 1; i < row.size(); ++i) sum += row[i];
    long double diff = 1.0L - sum;
    if (fabsl(diff) < 1e-18L) {
        // minor numerical difference -> renormalize to 1 exactly
        long double s = 0;
        for (size_t i = 1; i < row.size(); ++i) s += row[i];
        if (s <= 0) {
            long double per = 1.0L / (long double)(row.size() - 1);
            for (size_t i = 1; i < row.size(); ++i) row[i] = per;
        } else {
            for (size_t i = 1; i < row.size(); ++i) row[i] /= s;
        }
        return;
    }
    // add diff to largest element
    int idx = 1;
    for (size_t i = 2; i < row.size(); ++i) if (row[i] > row[idx]) idx = (int)i;
    row[idx] += diff;
    // ensure non-negative and renormalize
    long double newsum = 0.0L;
    for (size_t i = 1; i < row.size(); ++i) {
        if (row[i] < 0) row[i] = MIN_THRESHOLD;
        newsum += row[i];
    }
    if (newsum <= 0) {
        long double per = 1.0L / (long double)(row.size() - 1);
        for (size_t i = 1; i < row.size(); ++i) row[i] = per;
    } else {
        for (size_t i = 1; i < row.size(); ++i) row[i] /= newsum;
    }
}

// Helper: ensure row stochasticity for C-style array row[0..size]
void make_row_stochastic_array(long double row[], int size) {
    // size is the number of elements including index 0 (we'll use indices 1..size-1)
    long double sum = 0.0L;
    for (int i = 1; i < size; ++i) sum += row[i];
    long double diff = 1.0L - sum;
    if (fabsl(diff) < 1e-18L) {
        // renormalize to avoid tiny numeric error
        long double s = 0;
        for (int i = 1; i < size; ++i) s += row[i];
        if (s <= 0) {
            long double per = 1.0L / (long double)(size - 1);
            for (int i = 1; i < size; ++i) row[i] = per;
        } else {
            for (int i = 1; i < size; ++i) row[i] /= s;
        }
        return;
    }
    int idx = 1;
    for (int i = 2; i < size; ++i) if (row[i] > row[idx]) idx = i;
    row[idx] += diff;
    long double newsum = 0.0L;
    for (int i = 1; i < size; ++i) {
        if (row[i] < 0) row[i] = MIN_THRESHOLD;
        newsum += row[i];
    }
    if (newsum <= 0) {
        long double per = 1.0L / (long double)(size - 1);
        for (int i = 1; i < size; ++i) row[i] = per;
    } else {
        for (int i = 1; i < size; ++i) row[i] /= newsum;
    }
}

// Read seq files
bool read_seq_models(vector< vector<int> > &seqLines, vector<int> &seqLens) {
    ifstream f1("MODELS/seqLen.txt");
    if (!f1.is_open()) { cerr << "MODELS/seqLen.txt not found\n"; return false; }
    seqLens.clear();
    int x;
    while (f1 >> x) seqLens.push_back(x);
    f1.close();
    ifstream f2("MODELS/seq.txt");
    if (!f2.is_open()) { cerr << "MODELS/seq.txt not found\n"; return false; }
    seqLines.clear();
    string line;
    f2.clear(); f2.seekg(0);
    while (getline(f2, line)) {
        if (line.size() == 0) continue;
        stringstream ss(line);
        vector<int> seq;
        int v;
        while (ss >> v) seq.push_back(v);
        seqLines.push_back(seq);
    }
    f2.close();
    if (seqLens.size() != seqLines.size()) {
        if (seqLens.empty()) {
            for (size_t i = 0; i < seqLines.size(); ++i) seqLens.push_back((int)seqLines[i].size());
        }
    }
    return true;
}

// Forward (fills global g_alpha) and returns prob (non-log)
long double forward_prob(const HMM &model, const vector<int> &O, vector< vector<long double> > &alpha_out) {
    int T = (int)O.size();
    int Nn = model.Nstates;
    if (T == 0 || Nn == 0) return 0.0L;
    g_alpha.assign(T+1, vector<long double>(Nn+1, 0.0L));
    for (int i = 1; i <= Nn; ++i) g_alpha[1][i] = model.Pi[i] * model.B[i][ O[0] ];
    for (int t = 1; t < T; ++t) {
        for (int j = 1; j <= Nn; ++j) {
            long double s = 0;
            for (int i = 1; i <= Nn; ++i) s += g_alpha[t][i] * model.A[i][j];
            g_alpha[t+1][j] = s * model.B[j][ O[t] ];
        }
    }
    long double p = 0;
    for (int i = 1; i <= Nn; ++i) p += g_alpha[T][i];
    alpha_out = g_alpha;
    return p;
}

// Backward (fills global g_beta)
void backward_prob(const HMM &model, const vector<int> &O, vector< vector<long double> > &beta_out) {
    int T = (int)O.size();
    int Nn = model.Nstates;
    if (T == 0 || Nn == 0) { g_beta.clear(); beta_out = g_beta; return; }
    g_beta.assign(T+1, vector<long double>(Nn+1, 0.0L));
    for (int i = 1; i <= Nn; ++i) g_beta[T][i] = 1.0L;
    for (int t = T-1; t >= 1; --t) {
        for (int i = 1; i <= Nn; ++i) {
            long double s = 0;
            for (int j = 1; j <= Nn; ++j) s += model.A[i][j] * model.B[j][ O[t] ] * g_beta[t+1][j];
            g_beta[t][i] = s;
        }
    }
    beta_out = g_beta;
}

// Compute xi and gamma (fills global g_xi, g_gamma)
void compute_xi_gamma(const HMM &model, const vector<int> &O) {
    int T = (int)O.size();
    int Nn = model.Nstates;
    g_xi.assign(T+1, vector< vector<long double> >(Nn+1, vector<long double>(Nn+1, 0.0L)));
    g_gamma.assign(T+1, vector<long double>(Nn+1, 0.0L));
    if (T <= 1) return;
    for (int t = 1; t <= T-1; ++t) {
        long double denom = 0;
        for (int i = 1; i <= Nn; ++i) for (int j = 1; j <= Nn; ++j) denom += g_alpha[t][i] * model.A[i][j] * model.B[j][O[t]] * g_beta[t+1][j];
        if (denom == 0) denom = 1e-300L;
        for (int i = 1; i <= Nn; ++i) {
            for (int j = 1; j <= Nn; ++j) {
                g_xi[t][i][j] = (g_alpha[t][i] * model.A[i][j] * model.B[j][O[t]] * g_beta[t+1][j]) / denom;
                g_gamma[t][i] += g_xi[t][i][j];
            }
        }
    }
    int t = T;
    long double denom2 = 0;
    for (int i = 1; i <= Nn; ++i) denom2 += g_alpha[t][i] * g_beta[t][i];
    if (denom2 == 0) denom2 = 1e-300L;
    for (int i = 1; i <= Nn; ++i) g_gamma[t][i] = (g_alpha[t][i] * g_beta[t][i]) / denom2;
}

// Viterbi (non-log) with per-time scaling to avoid underflow.
// Returns p* (probability) and fills qstar (optimal state sequence).
long double viterbi_no_log(const HMM &model, const vector<int> &O, vector<int> &qstar) {
    int T = (int)O.size();
    int Nn = model.Nstates;
    qstar.assign(max(1, T), 1);
    if (T == 0 || Nn == 0) return 0.0L;

    // Prepare tables, clamp zeros
    vector< vector<long double> > A(Nn+1, vector<long double>(Nn+1, MIN_THRESHOLD));
    vector< vector<long double> > B(Nn+1, vector<long double>(model.Mobs+1, MIN_THRESHOLD));
    vector<long double> Pi(Nn+1, MIN_THRESHOLD);

    for (int i = 1; i <= Nn; ++i) {
        Pi[i] = (model.Pi[i] > 0 ? model.Pi[i] : MIN_THRESHOLD);
        for (int j = 1; j <= Nn; ++j) A[i][j] = (model.A[i][j] > 0 ? model.A[i][j] : MIN_THRESHOLD);
        for (int k = 1; k <= model.Mobs; ++k) B[i][k] = (model.B[i][k] > 0 ? model.B[i][k] : MIN_THRESHOLD);
    }

    // delta[t][i] -- keep only two rows to save memory
    vector<long double> prev(Nn+1, 0.0L), curr(Nn+1, 0.0L);
    vector< vector<int> > psi(T+1, vector<int>(Nn+1, 0));

    // scale factors (we store them so we can reconstruct unscaled p* if needed)
    vector<long double> scales(T+1, 1.0L); // scales[1] is scale for t=1

    // INIT
    long double maxv = 0.0L;
    for (int i = 1; i <= Nn; ++i) {
        prev[i] = Pi[i] * B[i][ O[0] ];
        if (prev[i] > maxv) maxv = prev[i];
    }
    if (maxv <= 0) maxv = MIN_THRESHOLD;
    // scale (divide by maxv) to keep values <= 1
    for (int i = 1; i <= Nn; ++i) prev[i] /= maxv;
    scales[1] = maxv;

    // RECURSION
    for (int t = 1; t <= T-1; ++t) {
        // compute curr[j] = max_i prev[i] * A[i][j]  then * B[j][O[t]]
        for (int j = 1; j <= Nn; ++j) {
            long double bestVal = 0.0L;
            int bestState = 1;
            for (int i = 1; i <= Nn; ++i) {
                long double cand = prev[i] * A[i][j];
                if (cand > bestVal) { bestVal = cand; bestState = i; }
            }
            curr[j] = bestVal * B[j][ O[t] ];
            psi[t+1][j] = bestState;
        }
        // scale current row to avoid underflow
        long double maxc = 0.0L;
        for (int j = 1; j <= Nn; ++j) if (curr[j] > maxc) maxc = curr[j];
        if (maxc <= 0) maxc = MIN_THRESHOLD;
        for (int j = 1; j <= Nn; ++j) curr[j] /= maxc;
        scales[t+1] = maxc;
        // swap prev/curr
        prev.swap(curr);
    }

    // termination: find best final state
    long double bestFinal = 0.0L;
    int bestState = 1;
    for (int i = 1; i <= Nn; ++i) {
        if (prev[i] > bestFinal) { bestFinal = prev[i]; bestState = i; }
    }
    if (bestFinal <= 0) bestFinal = MIN_THRESHOLD;

    // backtrack to get qstar (remember psi indices)
    qstar[T-1] = bestState;
    for (int t = T-1; t >= 2; --t) qstar[t-2] = psi[t+1][ qstar[t-1] ];

    // reconstruct (approx) unscaled probability:
    // p* = bestFinal * product_{t=1..T} scales[t]
    long double prod = 1.0L;
    for (int t = 1; t <= T; ++t) {
        prod *= scales[t];
        if (prod <= 0) prod = MIN_THRESHOLD;
    }
    long double pstar = bestFinal * prod;
    if (pstar <= 0) pstar = MIN_THRESHOLD;
    return pstar;
}

// Baum-Welch with Viterbi-based acceptance loop as described (uses non-log Viterbi)
HMM baum_welch_train(const vector<int> &O, int max_iters = 30) {
    int T = (int)O.size();
    HMM model(N, M);

    // Initialize pi, A, B: feed-forward model (self and next only)
    for (int i = 1; i <= N; ++i) {
        for (int j = 1; j <= N; ++j) model.A[i][j] = 0.0L;
        for (int k = 1; k <= M; ++k) model.B[i][k] = 1.0L / (long double)M;
        model.Pi[i] = (i == 1 ? 1.0L : 0.0L);
    }
    // feed-forward A initialization (self and next)
    for (int i = 1; i <= N; ++i) {
        if (i == N) {
            model.A[i][i] = 1.0L; // stay in last state
        } else {
            model.A[i][i] = 0.5L;
            model.A[i][i+1] = 0.5L;
        }
    }

    // Ensure stochastic rows
    for (int i = 1; i <= N; ++i) {
        // model.A[i] and model.B[i] are vectors, use helper
        make_row_stochastic(model.A[i]);
        make_row_stochastic(model.B[i]);
    }

    // Viterbi initial
    vector<int> qstar;
    long double p_old = viterbi_no_log(model, O, qstar);

    cout << "Initial Viterbi p*: " << scientific << p_old << "\n";
    cout << "Initial Viterbi q* states: ";
    for (size_t ii = 0; ii < qstar.size(); ++ii) cout << qstar[ii] << (ii+1 < qstar.size() ? ' ' : '\n');
    cout << "Observation sequence: ";
    for (int t = 0; t < T; ++t) cout << O[t] << (t+1 < T ? ' ' : '\n');

    bool improved = true;
    int iter = 0;
    while (improved && iter < max_iters) {
        ++iter;
        // E-step: forward/backward and compute xi/gamma using globals
        forward_prob(model, O, g_alpha); // fills g_alpha
        backward_prob(model, O, g_beta);  // fills g_beta
        compute_xi_gamma(model, O);       // fills g_xi, g_gamma

        // M-step: compute new model parameters (lambda_bar)
        HMM newm(N, M);
        // Pi
        for (int i = 1; i <= N; ++i) newm.Pi[i] = g_gamma[1][i];
        // A
        for (int i = 1; i <= N; ++i) {
            long double denom = 0;
            for (int t = 1; t <= T-1; ++t) denom += g_gamma[t][i];
            if (denom == 0) denom = 1e-300L;
            for (int j = 1; j <= N; ++j) {
                long double numer = 0;
                for (int t = 1; t <= T-1; ++t) numer += g_xi[t][i][j];
                long double val = numer / denom;
                if (val < MIN_THRESHOLD) val = MIN_THRESHOLD;
                newm.A[i][j] = val;
            }
        }
        // B
        for (int j = 1; j <= N; ++j) {
            long double denom = 0;
            for (int t = 1; t <= T; ++t) denom += g_gamma[t][j];
            if (denom == 0) denom = 1e-300L;
            for (int k = 1; k <= M; ++k) {
                long double numer = 0;
                for (int t = 1; t <= T; ++t) if (O[t-1] == k) numer += g_gamma[t][j];
                long double val = numer / denom;
                if (val < MIN_THRESHOLD) val = MIN_THRESHOLD;
                newm.B[j][k] = val;
            }
        }
        // Ensure stochasticity & no zeros
        for (int i = 1; i <= N; ++i) {
            for (int k = 1; k <= M; ++k) if (newm.B[i][k] <= 0) newm.B[i][k] = MIN_THRESHOLD;
            make_row_stochastic(newm.B[i]);
            for (int j = 1; j <= N; ++j) if (newm.A[i][j] <= 0) newm.A[i][j] = MIN_THRESHOLD;
            make_row_stochastic(newm.A[i]);
        }
        // PI stochastic fix
        {
            long double sumPi = 0;
            for (int i = 1; i <= N; ++i) sumPi += newm.Pi[i];
            if (fabsl(1.0L - sumPi) > 1e-18L) {
                int idx = 1;
                for (int i = 2; i <= N; ++i) if (newm.Pi[i] > newm.Pi[idx]) idx = i;
                newm.Pi[idx] += (1.0L - sumPi);
            }
            long double norm = 0;
            for (int i = 1; i <= N; ++i) if (newm.Pi[i] < MIN_THRESHOLD) newm.Pi[i] = MIN_THRESHOLD;
            for (int i = 1; i <= N; ++i) norm += newm.Pi[i];
            for (int i = 1; i <= N; ++i) newm.Pi[i] /= norm;
        }

        // compute viterbi p for newm
        vector<int> qstar_new;
        long double p_new = viterbi_no_log(newm, O, qstar_new);
        cout << "Iter " << iter << " | old p*=" << scientific << p_old << " new p*=" << p_new << "\n";
        cout << "Viterbi q* (new model): ";
        for (size_t ii = 0; ii < qstar_new.size(); ++ii) cout << qstar_new[ii] << (ii+1 < qstar_new.size() ? ' ' : '\n');

        // check improvement: p* should increase
        if (p_new > p_old + 1e-18L) {
            model = newm;
            p_old = p_new;
            qstar = qstar_new;
            improved = true;
        } else {
            improved = false;
            cout << "No improvement in p*; stopping iterations.\n";
        }
    } // iter loop

    // final model returned (already stored in 'model')
    // final normalization: ensure every row stochastic, B has no zeros
    for (int i = 1; i <= N; ++i) {
        for (int k = 1; k <= M; ++k) if (model.B[i][k] <= 0) model.B[i][k] = MIN_THRESHOLD;
        // normalize B row
        long double sumB = 0;
        for (int k = 1; k <= M; ++k) sumB += model.B[i][k];
        if (sumB <= 0) {
            for (int k = 1; k <= M; ++k) model.B[i][k] = 1.0L / (long double)M;
        } else {
            for (int k = 1; k <= M; ++k) model.B[i][k] /= sumB;
        }
        for (int j = 1; j <= N; ++j) if (model.A[i][j] <= 0) model.A[i][j] = MIN_THRESHOLD;
        make_row_stochastic(model.A[i]);
    }
    // PI normalization
    long double sumPi = 0;
    for (int i = 1; i <= N; ++i) sumPi += model.Pi[i];
    if (sumPi <= 0) {
        for (int i = 1; i <= N; ++i) model.Pi[i] = 1.0L / (long double)N;
    } else {
        for (int i = 1; i <= N; ++i) model.Pi[i] /= sumPi;
    }

    return model;
}

void train_models_from_seq() {
    vector< vector<int> > seqLines;
    vector<int> seqLens;
    if (!read_seq_models(seqLines, seqLens)) {
        cerr << "Error reading seq files for training\n";
        return;
    }
    if ((int)seqLines.size() < TOTAL_DIGITS * UTTERANCES_PER_DIGIT) {
        cerr << "Warning: seqLines contains " << seqLines.size() << " sequences, expected " << TOTAL_DIGITS * UTTERANCES_PER_DIGIT << "\n";
    }
    for (int d = 0; d < TOTAL_DIGITS; ++d) {
        for (int i = 1; i <= N; ++i) for (int j = 1; j <= N; ++j) avgA[d][i][j] = 0.0L;
        for (int i = 1; i <= N; ++i) for (int k = 1; k <= M; ++k) avgB[d][i][k] = 0.0L;
        for (int i = 1; i <= N; ++i) avgPI[d][i] = 0.0L;
        int baseIndex = d * UTTERANCES_PER_DIGIT;
        int trained_count = 0;
        for (int u = 0; u < TRAIN_PER_DIGIT; ++u) {
            int recIndex = baseIndex + u;
            if (recIndex >= (int)seqLines.size()) break;
            vector<int> O = seqLines[recIndex];
            if (O.empty()) continue;
            // train per-utterance model (Baum-Welch with Viterbi improvement loop)
            HMM hm = baum_welch_train(O, 40);
            for (int i = 1; i <= N; ++i) {
                avgPI[d][i] += hm.Pi[i];
                for (int j = 1; j <= N; ++j) avgA[d][i][j] += hm.A[i][j];
                for (int k = 1; k <= M; ++k) avgB[d][i][k] += hm.B[i][k];
            }
            ++trained_count;
        }
        if (trained_count == 0) { cerr << "No training utterances for digit " << d << "\n"; continue; }
        for (int i = 1; i <= N; ++i) {
            avgPI[d][i] /= trained_count;
            for (int j = 1; j <= N; ++j) avgA[d][i][j] /= trained_count;
            for (int k = 1; k <= M; ++k) avgB[d][i][k] /= trained_count;
        }

        // Ensure stochasticity and handle zeros in B after averaging
        for (int i = 1; i <= N; ++i) {
            for (int k = 1; k <= M; ++k) if (avgB[d][i][k] <= 0) avgB[d][i][k] = MIN_THRESHOLD;
            // normalize B row
            long double sumB = 0;
            for (int k = 1; k <= M; ++k) sumB += avgB[d][i][k];
            if (sumB <= 0) {
                for (int k = 1; k <= M; ++k) avgB[d][i][k] = 1.0L / (long double)M;
            } else {
                for (int k = 1; k <= M; ++k) avgB[d][i][k] /= sumB;
            }
            for (int j = 1; j <= N; ++j) if (avgA[d][i][j] <= 0) avgA[d][i][j] = MIN_THRESHOLD;
            long double sumA = 0;
            for (int j = 1; j <= N; ++j) sumA += avgA[d][i][j];
            if (sumA <= 0) {
                for (int j = 1; j <= N; ++j) avgA[d][i][j] = 1.0L / (long double)N;
            } else {
                for (int j = 1; j <= N; ++j) avgA[d][i][j] /= sumA;
            }
        }
        // PI normalization and stochastic fix
        {
            long double sumPi = 0;
            for (int i = 1; i <= N; ++i) sumPi += avgPI[d][i];
            if (sumPi <= 0) {
                for (int i = 1; i <= N; ++i) avgPI[d][i] = 1.0L / (long double)N;
            } else {
                for (int i = 1; i <= N; ++i) avgPI[d][i] /= sumPi;
            }
        }

        ensure_dir("output");
        ensure_dir("output/avgmodels");
        char a_fn[256], b_fn[256], pi_fn[256];
        sprintf(a_fn, "output/avgmodels/digit_%d_A.txt", d);
        sprintf(b_fn, "output/avgmodels/digit_%d_B.txt", d);
        sprintf(pi_fn, "output/avgmodels/digit_%d_PI.txt", d);
        FILE *fa = fopen(a_fn, "w");
        FILE *fb = fopen(b_fn, "w");
        FILE *fp = fopen(pi_fn, "w");
        if (fa) {
            for (int i = 1; i <= N; ++i) {
                for (int j = 1; j <= N; ++j) fprintf(fa, "%.12Le ", avgA[d][i][j]);
                fprintf(fa, "\n");
            }
            fclose(fa);
        }
        if (fb) {
            for (int i = 1; i <= N; ++i) {
                for (int k = 1; k <= M; ++k) fprintf(fb, "%.12Le ", avgB[d][i][k]);
                fprintf(fb, "\n");
            }
            fclose(fb);
        }
        if (fp) {
            for (int i = 1; i <= N; ++i) fprintf(fp, "%.12Le ", avgPI[d][i]);
            fprintf(fp, "\n");
            fclose(fp);
        }
        cout << "Trained and wrote averaged model for digit " << d << " (trained on " << trained_count << " utts)\n";
    }
}

HMM load_avg_model_digit(int d) {
    HMM model(N, M);
    for (int i = 1; i <= N; ++i) for (int j = 1; j <= N; ++j) model.A[i][j] = avgA[d][i][j];
    for (int i = 1; i <= N; ++i) for (int k = 1; k <= M; ++k) model.B[i][k] = avgB[d][i][k];
    for (int i = 1; i <= N; ++i) model.Pi[i] = avgPI[d][i];
    return model;
}

long double forward_prob_load(const HMM &model, const vector<int> &O) {
    vector< vector<long double> > alpha;
    return forward_prob(model, O, alpha);
}

// -------------------- TESTING --------------------

void test_on_files_and_report_accuracy() {
    vector< vector<int> > seqLines;
    vector<int> seqLens;
    if (!read_seq_models(seqLines, seqLens)) return;
    int correct_total = 0;
    int total = 0;
    for (int d = 0; d < TOTAL_DIGITS; ++d) {
        int baseIndex = d * UTTERANCES_PER_DIGIT;
        int correct = 0;
        for (int t = 0; t < TEST_PER_DIGIT; ++t) {
            int idx = baseIndex + t;
            if (idx >= (int)seqLines.size()) continue;
            vector<int> O = seqLines[idx];
            long double bestP = -1.0L;
            int bestD = -1;
            for (int dd = 0; dd < TOTAL_DIGITS; ++dd) {
                HMM hm = load_avg_model_digit(dd);
                if (O.empty()) { cout << "No frames detected for test input\n"; return; }
                vector<int> qtmp;
                long double p = viterbi_no_log(hm, O, qtmp);
                if (p > bestP) { bestP = p; bestD = dd; }
            }
            if (bestD == d) ++correct;
            ++total;
        }
        correct_total += correct;
        cout << "Digit " << d << " correct out of " << TEST_PER_DIGIT << ": " << correct << "\n";
    }
    cout << "Overall accuracy: " << (total > 0 ? (100.0 * (long double)correct_total / (long double)total) : 0.0) << "% (" << correct_total << "/" << total << ")\n";
}

// -------------------- LIVE RECORDING (Windows) --------------------

short int waveInBuf[16025 * 3 * 2] = {0};
void record_live_to_file(const char *out_txt) {
    const int NUMPTS = 16025 * 2; // 2 seconds
    int sampleRate = 16025;
    HWAVEIN hWaveIn;
    MMRESULT result;
    WAVEFORMATEX pFormat;
    pFormat.wFormatTag = WAVE_FORMAT_PCM;
    pFormat.nChannels = 1;
    pFormat.nSamplesPerSec = sampleRate;
    pFormat.nAvgBytesPerSec = sampleRate * 2;
    pFormat.nBlockAlign = 2;
    pFormat.wBitsPerSample = 16;
    pFormat.cbSize = 0;
    result = waveInOpen(&hWaveIn, WAVE_MAPPER, &pFormat, 0L, 0L, WAVE_FORMAT_DIRECT);
    WAVEHDR WaveInHdr;
    WaveInHdr.lpData = (LPSTR)waveInBuf;
    WaveInHdr.dwBufferLength = NUMPTS * 2;
    WaveInHdr.dwBytesRecorded = 0;
    WaveInHdr.dwUser = 0L;
    WaveInHdr.dwFlags = 0L;
    WaveInHdr.dwLoops = 0L;
    waveInPrepareHeader(hWaveIn, &WaveInHdr, sizeof(WAVEHDR));
    result = waveInAddBuffer(hWaveIn, &WaveInHdr, sizeof(WAVEHDR));
    result = waveInStart(hWaveIn);
    cout << "Recording for 2 seconds...\n";
    Sleep(2000);
    waveInClose(hWaveIn);
    FILE *f = fopen(out_txt, "w");
    if (!f) { cerr << "Failed to open output file for live recording\n"; return; }
    for (int i = 0; i < NUMPTS; ++i) fprintf(f, "%d\n", (int)waveInBuf[i]);
    fclose(f);
    cout << "Saved live recording to " << out_txt << "\n";
}

void live_recognition() {
    ensure_dir("tmp");
    const char *livefile = "tmp/live_input.txt";
    record_live_to_file(livefile);
    Recording rec;
    rec.filename = livefile;
    if (!read_sample_file(livefile, rec)) { cerr << "Failed to read live file\n"; return; }
    vector<long double> silenceSamples;
    process_recording(rec, silenceSamples);
    vector<int> obs;
    for (size_t f = 0; f < rec.cis.size(); ++f) {
        int bestk = 0; long double bestd = 1e300L;
        for (int k = 0; k < CB_SIZE; ++k) {
            long double d = 0;
            for (int p = 1; p <= P; ++p) {
                long double diff = rec.cis[f][p] - codebook[k][p-1];
                d += (long double)tokhuraWgt[p-1] * diff * diff;
            }
            if (d < bestd) { bestd = d; bestk = k; }
        }
        obs.push_back(bestk + 1);
    }
    long double bestP = -1.0L;
    int bestD = -1;
    for (int d = 0; d < TOTAL_DIGITS; ++d) {
        HMM hm = load_avg_model_digit(d);
        if (obs.empty()) { cout << "No frames detected for live input\n"; return; }
        vector<int> qtmp;
        long double p = viterbi_no_log(hm, obs, qtmp);
        cout << "Digit " << d << " prob: " << scientific << p << "\n";
        if (p > bestP) { bestP = p; bestD = d; }
    }
    cout << "Live input recognized as digit: " << bestD << " (prob " << bestP << ")\n";
}

// -------------------- MAIN PIPELINE --------------------

int main(int argc, char* argv[]) {
    cout << "Digit recognition Project\n";
    ensure_dir("INPUT");
    ensure_dir("MODELS");
    ensure_dir("output");
    ensure_dir("output/avgmodels");
    ensure_dir("results");
    ensure_dir("tmp");
	cout<<"Loading pre-recorded files...."<<endl;
    recordings.clear();
    for (int d = 0; d < TOTAL_DIGITS; ++d) {
        for (int u = 1; u <= UTTERANCES_PER_DIGIT; ++u) {
            string fname = make_input_name(d, u);
            Recording rec;
            rec.filename = fname;
            if (!read_sample_file(fname, rec)) {
                cerr << "Warning: could not open " << fname << " -- program expects this file. Continue? (y/n): ";
                char c; cin >> c;
                if (c != 'y' && c != 'Y') return 1;
            }
            recordings.push_back(rec);
        }
    }

    if (recordings.size() == 0) {
        cerr << "No recordings loaded. Make sure ./INPUT contains files named " << ROLL << "_" << LANG << "_<d>_<i>.txt\n";
        return 1;
    }
    cout << "Loaded " << recordings.size() << " recording file entries\n";

    vector<long double> silenceSamples;
    long double dc = compute_dc_shift_and_silence_energy(silenceSamples);
    cout << "Estimated DC shift from silence blocks: " << dc << " (silenceSamples count: " << silenceSamples.size() << ")\n";

    cout << "Processing recordings to extract Ci per frame...\n";
    for (size_t r = 0; r < recordings.size(); ++r) {
        process_recording(recordings[r], silenceSamples);
        cout << "Processed " << r+1 << "/" << recordings.size() << " frames: " << recordings[r].cis.size() << " frames\n";
    }

    vector< vector<long double> > universe;
    for (size_t r = 0; r < recordings.size(); ++r) {
        for (size_t f = 0; f < recordings[r].cis.size(); ++f) {
            universe.push_back(recordings[r].cis[f]);
        }
    }
    if (universe.empty()) {
        cerr << "No frames available to build codebook. Abort.\n";
        return 1;
    }
    cout << "Universe size (total frames): " << universe.size() << "\n";

    build_codebook(universe);
    map_frames_to_indices_and_write_seq();

    cout << "Training HMM models per digit (this may take time)...\n";
    train_models_from_seq();

    cout << "Testing on pre-recorded files (first " << TEST_PER_DIGIT << " utterances per digit used as test)...\n";
    test_on_files_and_report_accuracy();

	char ch = 'i';

while (true) {
    cout << "\nPress 'L' for live recording, 'E' to exit: ";
    cin >> ch;

    ch = toupper(ch); // convert to uppercase

    if (ch == 'E') break;

    if (ch == 'L') {
        cout << "Live recording and recognition:\n";
        live_recognition();
    }
}

cout << "Done.\n";

    return 0;
}
