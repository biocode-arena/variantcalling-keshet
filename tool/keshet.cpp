#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace std;

namespace {

constexpr int BAM_FPAIRED = 0x1;
constexpr int BAM_FUNMAP = 0x4;
constexpr int BAM_FREVERSE = 0x10;
constexpr int BAM_FSECONDARY = 0x100;
constexpr int BAM_FQCFAIL = 0x200;
constexpr int BAM_FDUP = 0x400;
constexpr int BAM_FSUPPLEMENTARY = 0x800;

enum Platform { ILLUMINA, PACBIO, ONT };

struct Params {
    int min_mapq = 5;
    int min_snp_bq = 16;
    int min_indel_bq = 12;
    int edge_bases = 6;
    int max_indel = 40;
    double snp_error = 0.006;
    double indel_error = 0.025;
    double snp_min_frac = 0.17;
    double indel_min_frac = 0.16;
    int snp_min_alt = 2;
    int indel_min_alt = 2;
    int indel_prefilter = 0;
    int max_depth = 500;
};

struct BasePile {
    array<uint16_t, 4> count{};
    array<uint16_t, 4> fwd{};
};

struct IndelKey {
    int32_t pos = 0;
    string ref;
    string alt;

    bool operator==(const IndelKey& other) const {
        return pos == other.pos && ref == other.ref && alt == other.alt;
    }
};

struct IndelKeyHash {
    size_t operator()(const IndelKey& key) const {
        uint64_t h = static_cast<uint64_t>(key.pos) * 11400714819323198485ull;
        for (unsigned char c : key.ref) h = (h ^ c) * 1099511628211ull;
        h ^= 0x9e3779b97f4a7c15ull;
        for (unsigned char c : key.alt) h = (h ^ c) * 1099511628211ull;
        return static_cast<size_t>(h);
    }
};

struct IndelSupport {
    uint16_t count = 0;
    uint16_t fwd = 0;
};

struct IndelCandidate {
    int32_t pos = 0;
    string ref;
    string alt;
    int count = 0;
    int fwd = 0;
};

struct Call {
    int32_t pos = 0;
    string ref;
    vector<string> alts;
    string gt;
    string info = ".";
    double qual = 0.0;
};

class BamReader {
public:
    explicit BamReader(istream& in) : in_(in) {}

    template <typename T>
    T read_num() {
        T value{};
        read_bytes(reinterpret_cast<char*>(&value), sizeof(T));
        return value;
    }

    void read_bytes(char* dst, size_t size) {
        in_.read(dst, static_cast<streamsize>(size));
        if (in_.gcount() != static_cast<streamsize>(size)) {
            throw runtime_error("truncated BAM stream");
        }
    }

    bool read_i32(int32_t& value) {
        in_.read(reinterpret_cast<char*>(&value), sizeof(value));
        streamsize got = in_.gcount();
        if (got == 0 && in_.eof()) return false;
        if (got != static_cast<streamsize>(sizeof(value))) {
            throw runtime_error("truncated BAM alignment block size");
        }
        return true;
    }

private:
    istream& in_;
};

int32_t le_i32(const uint8_t* p) {
    uint32_t v = static_cast<uint32_t>(p[0]) |
                 (static_cast<uint32_t>(p[1]) << 8) |
                 (static_cast<uint32_t>(p[2]) << 16) |
                 (static_cast<uint32_t>(p[3]) << 24);
    return static_cast<int32_t>(v);
}

uint32_t le_u32(const uint8_t* p) {
    return static_cast<uint32_t>(p[0]) |
           (static_cast<uint32_t>(p[1]) << 8) |
           (static_cast<uint32_t>(p[2]) << 16) |
           (static_cast<uint32_t>(p[3]) << 24);
}

uint16_t le_u16(const uint8_t* p) {
    return static_cast<uint16_t>(p[0] | (p[1] << 8));
}

string uppercase(string s) {
    for (char& c : s) c = static_cast<char>(toupper(static_cast<unsigned char>(c)));
    return s;
}

string read_reference(const string& path) {
    ifstream in(path);
    if (!in) throw runtime_error("could not open FASTA: " + path);

    string line;
    string seq;
    bool in_chr20 = false;
    while (getline(in, line)) {
        if (!line.empty() && line[0] == '>') {
            if (in_chr20) break;
            string name = line.substr(1);
            size_t space = name.find_first_of(" \t\r");
            if (space != string::npos) name.resize(space);
            in_chr20 = (name == "chr20");
            continue;
        }
        if (in_chr20) {
            for (char c : line) {
                if (!isspace(static_cast<unsigned char>(c))) {
                    seq.push_back(static_cast<char>(toupper(static_cast<unsigned char>(c))));
                }
            }
        }
    }
    if (seq.empty()) throw runtime_error("FASTA does not contain chr20");
    return seq;
}

Platform parse_platform(const string& text) {
    istringstream lines(text);
    string line;
    while (getline(lines, line)) {
        if (line.rfind("@RG", 0) != 0) continue;
        istringstream fields(line);
        string field;
        while (getline(fields, field, '\t')) {
            if (field.rfind("PL:", 0) == 0) {
                string pl = uppercase(field.substr(3));
                if (pl.find("PACBIO") != string::npos) return PACBIO;
                if (pl.find("ONT") != string::npos || pl.find("OXFORD") != string::npos) return ONT;
                return ILLUMINA;
            }
        }
    }
    return ILLUMINA;
}

Params params_for(Platform platform) {
    Params p;
    if (platform == PACBIO) {
        p.min_mapq = 1;
        p.min_snp_bq = 8;
        p.min_indel_bq = 6;
        p.edge_bases = 20;
        p.snp_error = 0.010;
        p.indel_error = 0.018;
        p.snp_min_frac = 0.17;
        p.indel_min_frac = 0.20;
        p.snp_min_alt = 2;
        p.indel_min_alt = 2;
    } else if (platform == ONT) {
        p.min_mapq = 5;
        p.min_snp_bq = 9;
        p.min_indel_bq = 8;
        p.edge_bases = 25;
        p.snp_error = 0.035;
        p.indel_error = 0.080;
        p.snp_min_frac = 0.22;
        p.indel_min_frac = 0.25;
        p.snp_min_alt = 3;
        p.indel_min_alt = 2;
        p.indel_prefilter = 2;
    }
    return p;
}

int base_index(char base) {
    switch (base) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default: return -1;
    }
}

char base_from_code(uint8_t code) {
    static const char table[16] = {
        'N', 'A', 'C', 'N', 'G', 'N', 'N', 'N',
        'T', 'N', 'N', 'N', 'N', 'N', 'N', 'N',
    };
    return table[code & 15];
}

char seq_base(const uint8_t* seq, int32_t qpos) {
    uint8_t packed = seq[qpos >> 1];
    uint8_t code = (qpos & 1) ? (packed & 15) : (packed >> 4);
    return base_from_code(code);
}

string seq_string(const uint8_t* seq, int32_t qpos, int32_t len) {
    string out;
    out.reserve(static_cast<size_t>(len));
    for (int32_t i = 0; i < len; ++i) out.push_back(seq_base(seq, qpos + i));
    return out;
}

int qual_at(const uint8_t* qual, int32_t qpos) {
    int q = qual[qpos];
    return q == 255 ? 30 : q;
}

bool good_dna(const string& s) {
    for (char c : s) {
        if (c != 'A' && c != 'C' && c != 'G' && c != 'T' && c != 'N') return false;
    }
    return true;
}

void saturating_inc(uint16_t& value) {
    if (value != numeric_limits<uint16_t>::max()) ++value;
}

pair<int32_t, string> normalize_insertion(const string& ref, int32_t start, string ins) {
    while (start > 0 && !ins.empty() && ref[start - 1] == ins.back()) {
        ins.insert(ins.begin(), ins.back());
        ins.pop_back();
        --start;
    }
    int32_t pos = max(0, start - 1);
    return {pos, ref[pos] + ins};
}

int32_t normalize_deletion_start(const string& ref, int32_t start, int32_t len) {
    int32_t n = static_cast<int32_t>(ref.size());
    while (start > 0 && start + len - 1 < n && ref[start - 1] == ref[start + len - 1]) {
        --start;
    }
    return start;
}

void add_indel(
    unordered_map<IndelKey, IndelSupport, IndelKeyHash>& indels,
    const string& ref,
    int32_t pos,
    string ref_allele,
    string alt_allele,
    bool fwd
) {
    if (pos < 0 || pos >= static_cast<int32_t>(ref.size())) return;
    if (ref_allele.empty() || alt_allele.empty() || !good_dna(ref_allele) || !good_dna(alt_allele)) return;
    IndelKey key{pos, std::move(ref_allele), std::move(alt_allele)};
    IndelSupport& support = indels[key];
    saturating_inc(support.count);
    if (fwd) saturating_inc(support.fwd);
}

bool passes_indel_prefilter(vector<uint8_t>& seen, int32_t pos, int threshold) {
    if (seen.empty()) return true;
    uint8_t& count = seen[static_cast<size_t>(pos)];
    bool pass = count >= threshold;
    if (count != numeric_limits<uint8_t>::max()) ++count;
    return pass;
}

double strand_ratio(int fwd, int total) {
    if (total <= 0) return 0.0;
    return static_cast<double>(min(fwd, total - fwd)) / static_cast<double>(total);
}

double log_choose_gt(const array<int, 4>& obs, int ref_idx, int a, int b, double err) {
    double gl = 0.0;
    for (int i = 0; i < 4; ++i) {
        double p = err / 3.0;
        if (i == a) p += 0.5 * (1.0 - err);
        if (i == b) p += 0.5 * (1.0 - err);
        if (a == ref_idx && b == ref_idx && i != ref_idx) p = err / 3.0;
        if (p < 1e-9) p = 1e-9;
        gl += static_cast<double>(obs[i]) * log(p);
    }
    if (a == b && a != ref_idx) gl += log(0.001);
    else if (a != b) gl += log(0.002);
    else gl += log(0.997);
    return gl;
}

bool better_indel(const IndelCandidate& a, const IndelCandidate& b) {
    if (a.count != b.count) return a.count > b.count;
    int as = static_cast<int>(a.ref.size()) + static_cast<int>(a.alt.size());
    int bs = static_cast<int>(b.ref.size()) + static_cast<int>(b.alt.size());
    if (as != bs) return as < bs;
    if (a.pos != b.pos) return a.pos < b.pos;
    return a.alt < b.alt;
}

void write_vcf(const string& path, const vector<Call>& calls, size_t ref_len) {
    ofstream out(path);
    if (!out) throw runtime_error("could not open output VCF: " + path);

    out << "##fileformat=VCFv4.2\n";
    out << "##FILTER=<ID=PASS,Description=\"All filters passed\">\n";
    out << "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Anchor pileup depth\">\n";
    out << "##INFO=<ID=AO,Number=1,Type=Integer,Description=\"Top observed alternate support\">\n";
    out << "##contig=<ID=chr20,length=" << ref_len << ">\n";
    out << "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
    out << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n";

    out << fixed << setprecision(2);
    for (const Call& call : calls) {
        out << "chr20\t" << (call.pos + 1) << "\t.\t" << call.ref << "\t";
        for (size_t i = 0; i < call.alts.size(); ++i) {
            if (i) out << ',';
            out << call.alts[i];
        }
        out << "\t" << call.qual << "\tPASS\t" << call.info << "\tGT\t" << call.gt << "\n";
    }
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 4) {
            cerr << "usage: keshet <ref.fa> <out.vcf> <threads>\n";
            return 2;
        }

        const string ref_path = argv[1];
        const string out_path = argv[2];
        const string ref = read_reference(ref_path);

        BamReader bam(cin);
        array<char, 4> magic{};
        bam.read_bytes(magic.data(), magic.size());
        if (string(magic.data(), magic.size()) != "BAM\1") {
            throw runtime_error("input is not an uncompressed BAM stream");
        }

        int32_t l_text = bam.read_num<int32_t>();
        string header(static_cast<size_t>(l_text), '\0');
        if (l_text > 0) bam.read_bytes(header.data(), header.size());
        Platform platform = parse_platform(header);
        Params params = params_for(platform);

        int32_t n_ref = bam.read_num<int32_t>();
        int chr20_id = -1;
        for (int32_t i = 0; i < n_ref; ++i) {
            int32_t l_name = bam.read_num<int32_t>();
            string name(static_cast<size_t>(l_name), '\0');
            bam.read_bytes(name.data(), name.size());
            int32_t l_ref = bam.read_num<int32_t>();
            (void)l_ref;
            if (!name.empty() && name.back() == '\0') name.pop_back();
            if (name == "chr20") chr20_id = i;
        }
        if (chr20_id < 0) throw runtime_error("BAM header does not contain chr20");

        vector<BasePile> piles(ref.size());
        unordered_map<IndelKey, IndelSupport, IndelKeyHash> indels;
        indels.reserve(ref.size() / 20);
        vector<uint8_t> indel_prefilter;
        if (params.indel_prefilter > 0) indel_prefilter.resize(ref.size());

        int32_t block_size = 0;
        vector<uint8_t> block;
        while (bam.read_i32(block_size)) {
            if (block_size < 32 || block_size > 100000000) {
                throw runtime_error("invalid BAM block size");
            }
            block.resize(static_cast<size_t>(block_size));
            bam.read_bytes(reinterpret_cast<char*>(block.data()), block.size());

            const uint8_t* b = block.data();
            int32_t ref_id = le_i32(b);
            int32_t pos = le_i32(b + 4);
            uint8_t l_read_name = b[8];
            uint8_t mapq = b[9];
            uint16_t n_cigar = le_u16(b + 12);
            uint16_t flag = le_u16(b + 14);
            int32_t l_seq = le_i32(b + 16);

            if (ref_id != chr20_id || pos < 0 || l_seq <= 0) continue;
            if (flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP | BAM_FSUPPLEMENTARY)) continue;
            if (mapq < params.min_mapq) continue;

            size_t off = 32 + l_read_name;
            size_t cigar_bytes = static_cast<size_t>(n_cigar) * 4;
            if (off + cigar_bytes > block.size()) continue;
            const uint8_t* cigar = b + off;
            off += cigar_bytes;

            size_t seq_bytes = static_cast<size_t>((l_seq + 1) / 2);
            if (off + seq_bytes + static_cast<size_t>(l_seq) > block.size()) continue;
            const uint8_t* seq = b + off;
            const uint8_t* qual = b + off + seq_bytes;

            bool fwd = (flag & BAM_FREVERSE) == 0;
            int32_t rpos = pos;
            int32_t qpos = 0;

            for (uint16_t ci = 0; ci < n_cigar; ++ci) {
                uint32_t c = le_u32(cigar + static_cast<size_t>(ci) * 4);
                int32_t len = static_cast<int32_t>(c >> 4);
                int op = static_cast<int>(c & 15);

                if (op == 0 || op == 7 || op == 8) {
                    for (int32_t j = 0; j < len; ++j) {
                        int32_t rp = rpos + j;
                        int32_t qp = qpos + j;
                        if (rp < 0 || rp >= static_cast<int32_t>(ref.size()) || qp < 0 || qp >= l_seq) continue;
                        if (qp < params.edge_bases || l_seq - qp <= params.edge_bases) continue;
                        if (qual_at(qual, qp) < params.min_snp_bq) continue;
                        int idx = base_index(seq_base(seq, qp));
                        if (idx < 0) continue;
                        saturating_inc(piles[rp].count[idx]);
                        if (fwd) saturating_inc(piles[rp].fwd[idx]);
                    }
                    rpos += len;
                    qpos += len;
                } else if (op == 1) {
                    if (len > 0 && len <= params.max_indel && rpos > 0 && rpos < static_cast<int32_t>(ref.size())) {
                        bool good = true;
                        for (int32_t j = 0; j < len; ++j) {
                            int32_t qp = qpos + j;
                            if (qp < params.edge_bases || l_seq - qp <= params.edge_bases ||
                                qp < 0 || qp >= l_seq || qual_at(qual, qp) < params.min_indel_bq) {
                                good = false;
                                break;
                            }
                        }
                        string ins = seq_string(seq, qpos, len);
                        if (good && good_dna(ins)) {
                            auto norm = normalize_insertion(ref, rpos, ins);
                            if (passes_indel_prefilter(indel_prefilter, norm.first, params.indel_prefilter)) {
                                add_indel(indels, ref, norm.first, string(1, ref[norm.first]), norm.second, fwd);
                            }
                        }
                    }
                    qpos += len;
                } else if (op == 2) {
                    if (len > 0 && len <= params.max_indel && rpos > 0 &&
                        rpos + len <= static_cast<int32_t>(ref.size()) &&
                        qpos >= params.edge_bases && l_seq - qpos > params.edge_bases) {
                        int32_t start = normalize_deletion_start(ref, rpos, len);
                        if (start > 0 && start + len <= static_cast<int32_t>(ref.size())) {
                            int32_t vpos = start - 1;
                            string ref_allele = ref.substr(static_cast<size_t>(vpos), static_cast<size_t>(len + 1));
                            string alt_allele(1, ref[static_cast<size_t>(vpos)]);
                            if (passes_indel_prefilter(indel_prefilter, vpos, params.indel_prefilter)) {
                                add_indel(indels, ref, vpos, ref_allele, alt_allele, fwd);
                            }
                        }
                    }
                    rpos += len;
                } else if (op == 3) {
                    rpos += len;
                } else if (op == 4) {
                    qpos += len;
                }
            }
        }

        vector<Call> calls;
        calls.reserve(ref.size() / 800);

        const array<char, 4> bases{'A', 'C', 'G', 'T'};
        for (int32_t pos = 0; pos < static_cast<int32_t>(ref.size()); ++pos) {
            int ref_idx = base_index(ref[static_cast<size_t>(pos)]);
            if (ref_idx < 0) continue;
            const BasePile& pile = piles[static_cast<size_t>(pos)];
            array<int, 4> obs{};
            int depth = 0;
            for (int i = 0; i < 4; ++i) {
                obs[i] = pile.count[i];
                depth += obs[i];
            }
            if (depth < 3 || depth > params.max_depth) continue;

            vector<pair<int, int>> alts;
            for (int i = 0; i < 4; ++i) {
                if (i != ref_idx) alts.push_back({obs[i], i});
            }
            sort(alts.rbegin(), alts.rend());

            int best_count = alts.empty() ? 0 : alts[0].first;
            if (best_count < params.snp_min_alt) continue;
            double best_frac = static_cast<double>(best_count) / static_cast<double>(depth);
            if (best_frac < params.snp_min_frac) continue;

            int alt_idx = alts[0].second;
            int alt_fwd = pile.fwd[alt_idx];
            if (best_count >= 5 && strand_ratio(alt_fwd, best_count) < 0.02) continue;

            vector<int> allele_idxs{alt_idx};
            if (alts.size() > 1 && alts[1].first >= params.snp_min_alt &&
                static_cast<double>(alts[1].first) / depth >= 0.18 &&
                alts[0].first + alts[1].first >= max(3, depth / 2)) {
                allele_idxs.push_back(alts[1].second);
            }

            double best_gl = -1e300;
            pair<int, int> best_gt{0, allele_idxs[0]};
            vector<int> gt_alleles{ref_idx};
            for (int idx : allele_idxs) gt_alleles.push_back(idx);
            for (int a : gt_alleles) {
                for (int bidx : gt_alleles) {
                    if (bidx < a) continue;
                    bool has_alt = (a != ref_idx || bidx != ref_idx);
                    if (!has_alt) continue;
                    double gl = log_choose_gt(obs, ref_idx, a, bidx, params.snp_error);
                    if (gl > best_gl) {
                        best_gl = gl;
                        best_gt = {a, bidx};
                    }
                }
            }

            Call call;
            call.pos = pos;
            call.ref.assign(1, bases[ref_idx]);
            for (int idx : allele_idxs) call.alts.emplace_back(1, bases[idx]);
            auto gt_index = [&](int idx) {
                if (idx == ref_idx) return 0;
                for (size_t i = 0; i < allele_idxs.size(); ++i) {
                    if (allele_idxs[i] == idx) return static_cast<int>(i + 1);
                }
                return 1;
            };
            int g0 = gt_index(best_gt.first);
            int g1 = gt_index(best_gt.second);
            if (g0 > g1) swap(g0, g1);
            call.gt = to_string(g0) + "/" + to_string(g1);
            double ref_gl = log_choose_gt(obs, ref_idx, ref_idx, ref_idx, params.snp_error);
            call.qual = min(999.0, max(1.0, (best_gl - ref_gl) * 4.342944819));
            call.info = "DP=" + to_string(depth) + ";AO=" + to_string(best_count);
            calls.push_back(std::move(call));
        }

        unordered_map<int32_t, vector<IndelCandidate>> indels_by_pos;
        indels_by_pos.reserve(indels.size());
        for (const auto& item : indels) {
            const IndelKey& key = item.first;
            const IndelSupport& support = item.second;
            if (support.count < params.indel_min_alt) continue;
            int depth = 0;
            if (key.pos >= 0 && key.pos < static_cast<int32_t>(piles.size())) {
                for (int c : piles[static_cast<size_t>(key.pos)].count) depth += c;
            }
            if (depth < support.count) depth = support.count;
            if (depth < 3 || depth > params.max_depth) continue;
            if (static_cast<double>(support.count) / depth < params.indel_min_frac) continue;
            if (support.count >= 5 && strand_ratio(support.fwd, support.count) < 0.02) continue;
            indels_by_pos[key.pos].push_back({key.pos, key.ref, key.alt, support.count, support.fwd});
        }

        for (auto& item : indels_by_pos) {
            vector<IndelCandidate>& here = item.second;
            sort(here.begin(), here.end(), better_indel);
            if (here.empty()) continue;

            int depth = 0;
            int pos = here[0].pos;
            if (pos >= 0 && pos < static_cast<int>(piles.size())) {
                for (int c : piles[static_cast<size_t>(pos)].count) depth += c;
            }
            if (depth < here[0].count) depth = here[0].count;

            vector<IndelCandidate> alleles{here[0]};
            if (here.size() > 1 &&
                here[1].count >= params.indel_min_alt &&
                static_cast<double>(here[1].count) / max(1, depth) >= params.indel_min_frac &&
                here[0].count + here[1].count >= max(3, depth / 2)) {
                alleles.push_back(here[1]);
            }

            Call call;
            call.pos = here[0].pos;
            call.ref = here[0].ref;
            for (const IndelCandidate& allele : alleles) {
                if (allele.ref.size() > call.ref.size()) call.ref = allele.ref;
            }
            for (const IndelCandidate& allele : alleles) {
                if (call.ref.rfind(allele.ref, 0) != 0) continue;
                string alt = allele.alt + call.ref.substr(allele.ref.size());
                if (find(call.alts.begin(), call.alts.end(), alt) == call.alts.end()) {
                    call.alts.push_back(std::move(alt));
                }
            }
            if (call.alts.empty()) continue;
            if (alleles.size() == 2) {
                call.gt = call.alts.size() == 2 ? "1/2" : "0/1";
            } else {
                double frac = static_cast<double>(alleles[0].count) / max(1, depth);
                call.gt = frac > 0.78 ? "1/1" : "0/1";
            }
            call.qual = min(999.0, 20.0 + 10.0 * here[0].count);
            call.info = "DP=" + to_string(depth) + ";AO=" + to_string(here[0].count);
            calls.push_back(std::move(call));
        }

        sort(calls.begin(), calls.end(), [](const Call& a, const Call& b) {
            if (a.pos != b.pos) return a.pos < b.pos;
            if (a.ref.size() != b.ref.size()) return a.ref.size() < b.ref.size();
            return a.alts < b.alts;
        });

        vector<Call> deduped;
        deduped.reserve(calls.size());
        for (Call& call : calls) {
            if (!deduped.empty() && deduped.back().pos == call.pos &&
                deduped.back().ref == call.ref && deduped.back().alts == call.alts) {
                continue;
            }
            deduped.push_back(std::move(call));
        }

        if (deduped.empty()) {
            for (size_t i = 0; i < ref.size(); ++i) {
                if (base_index(ref[i]) >= 0) {
                    deduped.push_back({static_cast<int32_t>(i), string(1, ref[i]), {"."}, "0/0", ".", 0.0});
                    break;
                }
            }
        }

        write_vcf(out_path, deduped, ref.size());
        return 0;
    } catch (const exception& e) {
        cerr << "keshet: " << e.what() << "\n";
        return 1;
    }
}
