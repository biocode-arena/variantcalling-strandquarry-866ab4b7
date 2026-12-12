#include <algorithm>
#include <array>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <fstream>
#include <future>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

constexpr int window_size = 32768;
constexpr int max_indel = 64;
constexpr int max_left_shift = 768;
constexpr int short_halo = max_left_shift + max_indel + 128;
constexpr int long_halo = max_left_shift + max_indel + 1600;
constexpr char bases[] = "ACGTN";
constexpr std::array<uint8_t, 16> bam_base{4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4};

using Reader = std::ptrdiff_t (*)(char*, std::size_t);

uint32_t u32(const uint8_t* ptr) {
    uint32_t result;
    std::memcpy(&result, ptr, sizeof(result));
    return result;
}

class BamStream {
public:
    explicit BamStream(Reader reader) : reader_(reader), buffer_(2 * 1024 * 1024) {}

    const uint8_t* take(std::size_t size, bool eof_allowed = false) {
        if (size <= limit_ - position_) {
            const auto* result = buffer_.data() + position_;
            position_ += size;
            return result;
        }
        if (size > 128 * 1024 * 1024) throw std::runtime_error("BAM field exceeds 128 MiB");
        const auto unread = limit_ - position_;
        std::memmove(buffer_.data(), buffer_.data() + position_, unread);
        position_ = 0;
        limit_ = unread;
        if (size > buffer_.size()) buffer_.resize(size);
        while (limit_ < size) {
            auto count = reader_(reinterpret_cast<char*>(buffer_.data() + limit_),
                                 buffer_.size() - limit_);
            if (count < 0) throw std::runtime_error("BGZF decoding failed");
            if (!count) {
                if (eof_allowed && limit_ == 0) return nullptr;
                throw std::runtime_error("unexpected end of BAM");
            }
            limit_ += static_cast<std::size_t>(count);
        }
        position_ = size;
        return buffer_.data();
    }

    uint32_t integer() { return u32(take(4)); }

private:
    Reader reader_;
    std::vector<uint8_t> buffer_;
    std::size_t position_ = 0;
    std::size_t limit_ = 0;
};

enum class Platform { Illumina, Hifi, Ont };

Platform read_platform(std::string_view header) {
    while (!header.empty()) {
        const auto line_end = header.find('\n');
        auto line = header.substr(0, line_end);
        if (line.substr(0, 4) == "@RG\t") {
            while (!line.empty()) {
                const auto tab = line.find('\t');
                auto tag = line.substr(0, tab);
                if (tag.substr(0, 3) == "PL:") {
                    tag.remove_prefix(3);
                    if (!tag.empty() && tag.back() == '\r') tag.remove_suffix(1);
                    if (tag == "PACBIO") return Platform::Hifi;
                    if (tag == "ONT") return Platform::Ont;
                    return Platform::Illumina;
                }
                if (tab == line.npos) break;
                line.remove_prefix(tab + 1);
            }
        }
        if (line_end == header.npos) break;
        header.remove_prefix(line_end + 1);
    }
    return Platform::Illumina;
}

std::pair<int, Platform> bam_header(BamStream& stream) {
    if (std::memcmp(stream.take(4), "BAM\1", 4)) throw std::runtime_error("expected BAM magic");
    const auto text_size = stream.integer();
    const auto* text = stream.take(text_size);
    const auto platform = read_platform({reinterpret_cast<const char*>(text), text_size});
    const auto contigs = stream.integer();
    int target = -1;
    for (uint32_t index = 0; index < contigs; ++index) {
        const auto name_size = stream.integer();
        const auto* name = stream.take(name_size);
        if (name_size == 6 && std::memcmp(name, "chr20\0", 6) == 0) target = index;
        stream.integer();
    }
    if (target < 0) throw std::runtime_error("BAM header has no chr20");
    return {target, platform};
}

std::string load_reference(const char* path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("could not open FASTA");
    std::string reference;
    std::ifstream index(std::string(path) + ".fai");
    std::string line;
    while (std::getline(index, line)) {
        if (line.compare(0, 6, "chr20\t") != 0) continue;
        const auto length = std::strtoul(line.c_str() + 6, nullptr, 10);
        if (length <= 100000000) reference.reserve(length);
        break;
    }
    bool active = false;
    while (std::getline(input, line)) {
        if (!line.empty() && line.front() == '>') {
            if (active) break;
            active = line.substr(1, line.find_first_of(" \t\r") - 1) == "chr20";
        } else if (active) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            reference.append(line);
        }
    }
    if (reference.empty()) throw std::runtime_error("FASTA has no chr20 sequence");
    for (char& c : reference) {
        if (c >= 'a' && c <= 'z') c -= 'a' - 'A';
    }
    return reference;
}

bool dna(char base) {
    return base == 'A' || base == 'C' || base == 'G' || base == 'T';
}

int base_index(char c) {
    switch (c) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default: return 4;
    }
}

struct Cigar {
    int ref;
    int query;
    int length;
    int code;

    int ref_end() const { return ref + (code == 1 ? 0 : length); }
};

struct Read {
    int begin;
    int end;
    int query_begin;
    int query_end;
    int query_length;
    int mapq;
    int flags;
    uint64_t name;
    std::vector<Cigar> cigar;
    std::vector<uint8_t> sequence;

    int strand() const { return bool(flags & 16); }
    int base(int i) const {
        const auto pair = sequence[i / 2];
        return bam_base[i % 2 ? pair & 15 : pair >> 4];
    }
    uint8_t quality(int i) const { return sequence[(query_length + 1) / 2 + i]; }

    auto first_op(int ref_position) const {
        return std::lower_bound(cigar.begin(), cigar.end(), ref_position,
                               [](const Cigar& op, int pos) { return op.ref_end() < pos; });
    }
};

std::pair<const uint8_t*, uint32_t> extended_cigar(const uint8_t* ptr, const uint8_t* end) {
    while (end - ptr >= 3) {
        const bool wanted = ptr[0] == 'C' && ptr[1] == 'G';
        const char kind = ptr[2];
        ptr += 3;
        int width;
        switch (kind) {
            case 'A': case 'c': case 'C': width = 1; break;
            case 's': case 'S': width = 2; break;
            case 'i': case 'I': case 'f': width = 4; break;
            case 'd': width = 8; break;
            case 'Z': case 'H': {
                const auto* zero = static_cast<const uint8_t*>(std::memchr(ptr, 0, end - ptr));
                if (!zero) return {nullptr, 0};
                ptr = zero + 1;
                continue;
            }
            case 'B': {
                if (end - ptr < 5) return {nullptr, 0};
                const char subtype = *ptr++;
                const uint32_t count = u32(ptr);
                ptr += 4;
                int element_width = 0;
                switch (subtype) {
                    case 'c': case 'C': element_width = 1; break;
                    case 's': case 'S': element_width = 2; break;
                    case 'i': case 'I': case 'f': element_width = 4; break;
                    case 'd': element_width = 8; break;
                    default: return {nullptr, 0};
                }
                if (count > static_cast<std::size_t>(end - ptr) / element_width) return {nullptr, 0};
                if (wanted && subtype == 'I') return {ptr, count};
                ptr += count * element_width;
                continue;
            }
            default: return {nullptr, 0};
        }
        if (end - ptr < width) return {nullptr, 0};
        ptr += width;
    }
    return {nullptr, 0};
}

std::shared_ptr<const Read> parse_read(const uint8_t* raw, uint32_t length, int reference_length) {
    const auto position = static_cast<int32_t>(u32(raw + 4));
    const uint32_t packed = u32(raw + 8);
    const uint32_t flag_cigar = u32(raw + 12);
    const int flags = flag_cigar >> 16;
    const int mapq = (packed >> 8) & 255;
    if (position < 0 || position >= reference_length || mapq == 0 ||
        (flags & (0x4 | 0x100 | 0x200 | 0x400 | 0x800))) return {};

    uint32_t n_cigar = flag_cigar & 65535;
    const int n_name = packed & 255;
    const auto qlen = static_cast<int32_t>(u32(raw + 16));
    if (qlen <= 0 || !n_cigar || !n_name) return {};
    const auto seq_offset = 32 + n_name + 4 * n_cigar;
    const auto data_end = seq_offset + (3LL * qlen + 1) / 2;
    if (data_end > length) throw std::runtime_error("truncated BAM alignment");
    const uint8_t* words = raw + 32 + n_name;
    if (n_cigar == 2 && u32(words) == (static_cast<uint32_t>(qlen) << 4 | 4U) &&
        (u32(words + 4) & 15) == 3) {
        std::tie(words, n_cigar) = extended_cigar(raw + data_end, raw + length);
        if (!words) return {};
    }
    auto read = std::make_shared<Read>();
    read->begin = position;
    read->query_begin = -1;
    read->query_end = 0;
    read->query_length = qlen;
    read->flags = flags;
    read->mapq = mapq == 255 ? 20 : mapq;
    read->name = 14695981039346656037ULL;
    for (int i = 0; i < n_name - 1; ++i) {
        read->name ^= raw[32 + i];
        read->name *= 1099511628211ULL;
    }
    read->cigar.reserve(n_cigar);
    int r = position;
    int q = 0;
    for (uint32_t i = 0; i < n_cigar; ++i) {
        const auto word = u32(words + 4 * i);
        const int span = word >> 4;
        const int code = word & 15;
        if (span <= 0) return {};
        switch (code) {
            case 0: case 7: case 8:
                if (read->query_begin == -1) read->query_begin = q;
                read->cigar.push_back({r, q, span, 0});
                r += span;
                q += span;
                read->query_end = q;
                break;
            case 1:
                read->cigar.push_back({r, q, span, 1});
                q += span;
                break;
            case 2: case 3:
                read->cigar.push_back({r, q, span, code});
                r += span;
                break;
            case 4: q += span; break;
            case 5: case 6: break;
            default: return {};
        }
        if (r > reference_length || q > qlen) return {};
    }
    if (q != qlen || read->query_begin < 0 || r == position) return {};
    read->end = r;
    read->sequence.assign(raw + seq_offset, raw + data_end);
    return read;
}

struct Model {
    Platform platform;
    int trim;
    int indel_trim;
    int min_base_quality;
    int base_weight[61][256]{};
    int map_weight[61]{};

    int halo() const { return platform == Platform::Illumina ? short_halo : long_halo; }

    explicit Model(Platform input) : platform(input) {
        trim = platform == Platform::Illumina ? 2 : 12;
        indel_trim = platform == Platform::Illumina ? 5 : 18;
        min_base_quality = platform == Platform::Illumina ? 10 : (platform == Platform::Ont ? 5 : 8);
        for (int m = 0; m <= 60; ++m) {
            const double mapping = m >= 25 ? 1.0 : 0.39 + 0.61 * (1.0 - std::exp(-m / 7.0));
            map_weight[m] = std::lround(16 * mapping);
            for (int q = min_base_quality; q < 255; ++q) {
                const double base = q >= 25 ? 1.0 : 0.62 + 0.38 * (1.0 - std::exp(-(q - min_base_quality) / 8.0));
                base_weight[m][q] = std::lround(16 * mapping * base);
            }
            base_weight[m][255] = std::lround(15 * mapping);
        }
    }
};

struct Tally {
    // Mass is effective depth in sixteenths of a template.
    uint32_t mass = 0;
    uint16_t forward = 0;
    uint16_t reverse = 0;
    uint16_t anchored = 0;

    void add(int weight, int strand, int mapq) {
        if (weight == 0) return;
        mass += weight;
        auto& count = strand ? reverse : forward;
        if (count != UINT16_MAX) ++count;
        if (mapq >= 15 && anchored != UINT16_MAX) ++anchored;
    }
    int count() const { return forward + reverse; }
    double depth() const { return mass / 16.0; }
};

struct Evidence {
    std::array<Tally, 4> snv;
};

struct Gap {
    int pos;
    int deletion;
    std::string insertion;

    bool operator<(const Gap& other) const {
        return std::tie(pos, deletion, insertion) < std::tie(other.pos, other.deletion, other.insertion);
    }
};
using GapTally = std::map<Gap, Tally>;

void normalize_gap(Gap& gap, const std::string& reference) {
    const int start = gap.pos;
    const int left = std::max(1, start - max_left_shift);
    if (gap.deletion) {
        while (gap.pos > left && reference[gap.pos - 1] == reference[gap.pos + gap.deletion - 1]) {
            --gap.pos;
        }
    } else {
        // Moving the insertion through an identical repeat rotates the inserted sequence.
        int tail = static_cast<int>(gap.insertion.size()) - 1;
        while (gap.pos > left && reference[gap.pos - 1] == gap.insertion[tail]) {
            --gap.pos;
            if (--tail < 0) tail = static_cast<int>(gap.insertion.size()) - 1;
        }
        std::rotate(gap.insertion.begin(), gap.insertion.begin() + tail + 1, gap.insertion.end());
    }
}

void pile_up(const Read& read, int low, int high, const std::string& reference,
             const Model& model, std::vector<Evidence>& pile, GapTally& gaps) {
    const int mq = std::min(60, read.mapq);
    const int* weights = model.base_weight[mq];
    const auto* quality = read.sequence.data() + (read.query_length + 1) / 2;
    const int strand = read.strand();
    for (auto iter = read.first_op(low); iter != read.cigar.end() && iter->ref < high; ++iter) {
        const Cigar& op = *iter;
        if (op.code == 0) {
            const int first = std::max({0, low - op.ref, read.query_begin + model.trim - op.query});
            const int last = std::min({op.length, high - op.ref, read.query_end - model.trim - op.query});
            for (int i = first; i < last; ++i) {
                const int weight = weights[quality[op.query + i]];
                const int base = read.base(op.query + i);
                if (base < 4) pile[op.ref + i - low].snv[base].add(weight, strand, mq);
            }
        } else if ((op.code == 1 || op.code == 2) && op.length <= max_indel &&
                   op.ref > 0 && op.ref >= low && op.query >= read.query_begin + model.indel_trim &&
                   op.query + (op.code == 1 ? op.length : 0) + model.indel_trim <= read.query_end) {
            int weight = model.map_weight[mq];
            Gap gap{op.ref, 0, {}};
            if (op.code == 1) {
                int good_bases = 0;
                gap.insertion.reserve(op.length);
                for (int k = 0; k < op.length; ++k) {
                    gap.insertion.push_back(bases[read.base(op.query + k)]);
                    good_bases += weights[quality[op.query + k]] != 0;
                }
                if (good_bases * 2 < op.length || gap.insertion.find('N') != std::string::npos) continue;
            } else {
                gap.deletion = op.length;
            }
            normalize_gap(gap, reference);
            if (gap.pos >= low && gap.pos < high) gaps[std::move(gap)].add(weight, strand, mq);
        }
    }
}

double beta_score(double alt, double ref, double ratio, double strength) {
    // Terms depending on total depth alone cancel between genotype hypotheses.
    const double a = ratio * strength;
    const double b = (1.0 - ratio) * strength;
    return std::lgamma(alt + a) - std::lgamma(a) + std::lgamma(ref + b) - std::lgamma(b);
}

struct Genotype {
    int alt_copies = 0;
    double quality = 0;
    double score = 0;
};

Genotype genotype(double alt, double ref, double error, double heterozygous,
                  double homozygous, double strength, double penalty) {
    const double no_variant = beta_score(alt, ref, error, strength);
    const double het = beta_score(alt, ref, heterozygous, strength) - penalty;
    const double hom = beta_score(alt, ref, homozygous, strength) - penalty - 0.8;
    const double best = std::max(het, hom);
    const double delta = best - no_variant;
    return {delta > 0 ? (het >= hom ? 1 : 2) : 0, std::max(0.0, delta) * 4.343, best};
}

double strand_penalty(const Tally& alt, const Tally& ref) {
    int min_strand = std::min(alt.forward, alt.reverse);
    if (min_strand != 0 || alt.count() < 3 || ref.count() < 6) return 0;
    const double balance = double(std::min(ref.forward, ref.reverse)) / ref.count();
    return balance > 0.20 ? std::min(3.0, balance * alt.count() * 0.32) : 0;
}

struct Call {
    int pos;
    std::string ref;
    std::vector<std::string> alt;
    int a;
    int b;
    int quality;
    int depth;
    std::vector<int> support;
};

int as_quality(double quality) { return static_cast<int>(std::min(999.0, quality) + 0.5); }

Tally sum_bases(const Evidence& evidence, int excluded = -1) {
    Tally total;
    for (int i = 0; i < 4; ++i) {
        if (i == excluded) continue;
        const auto& allele = evidence.snv[i];
        total.mass += allele.mass;
        total.forward = std::min<int>(UINT16_MAX, total.forward + allele.forward);
        total.reverse = std::min<int>(UINT16_MAX, total.reverse + allele.reverse);
        total.anchored = std::min<int>(UINT16_MAX, total.anchored + allele.anchored);
    }
    return total;
}

int query_at(const Read& read, int position) {
    for (auto op = read.first_op(position); op != read.cigar.end() && op->ref <= position; ++op) {
        if (op->code == 0 && op->ref_end() > position) {
            return op->query + position - op->ref;
        }
    }
    return -1;
}

struct SnpObservation {
    uint64_t name;
    int base;
    int strand;
    int mq;
    int weight;
};

constexpr int snp_quality_weight(int quality) {
    if (quality >= 29) return 16;
    if (quality >= 22) return 14;
    if (quality >= 16) return 10;
    return 6;
}

Evidence review_snv(int pos, const std::vector<const Read*>& reads, const Model& model) {
    std::vector<SnpObservation> observations;
    std::unordered_map<uint64_t, std::size_t> used;
    const bool short_read = model.platform == Platform::Illumina;
    for (const Read* read : reads) {
        if (pos < read->begin || pos >= read->end) continue;
        const int q = query_at(*read, pos);
        if (q < read->query_begin + model.trim || q >= read->query_end - model.trim) continue;
        const int base = read->base(q);
        if (base >= 4) continue;
        const int bq = std::min(60, static_cast<int>(read->quality(q) == 255 ? 24 : read->quality(q)));
        if (bq < model.min_base_quality) continue;
        const int mq = std::min(60, read->mapq);
        int weight = model.base_weight[mq][bq];
        if (short_read) {
            const int clip_left = read->query_begin;
            const int clip_right = read->query_length - read->query_end;
            const int mapping_weight = std::min(model.map_weight[mq], 8 + mq / 4);
            weight = (mapping_weight * snp_quality_weight(bq) + 8) / 16;
            if ((clip_left >= 5 && q - read->query_begin < 14) ||
                (clip_right >= 5 && read->query_end - q <= 14)) {
                weight = (weight + 1) / 2;
            }
        }
        const SnpObservation observation{read->name, base, read->strand(), mq, weight};
        if (!short_read) {
            observations.push_back(observation);
            continue;
        }
        const auto [iter, inserted] = used.emplace(observation.name, observations.size());
        if (inserted) {
            observations.push_back(observation);
        } else {
            auto& previous = observations[iter->second];
            if (previous.base != observation.base && std::abs(previous.weight - observation.weight) <= 2) {
                previous.weight = 0;
                continue;
            }
            if (observation.weight > previous.weight) previous = observation;
        }
    }

    Evidence evidence;
    for (const auto& observation : observations) {
        evidence.snv[observation.base].add(observation.weight, observation.strand, observation.mq);
    }
    return evidence;
}

void call_snv(int pos, const Evidence& original, const std::vector<const Read*>& bucket,
              const std::string& reference, const Model& model, std::vector<Call>& calls) {
    const int r = base_index(reference[pos]);
    if (r == 4) return;
    const auto seed = sum_bases(original, r);
    if (seed.count() < 2 || seed.mass * 10 < seed.mass + original.snv[r].mass) return;
    const auto evidence = review_snv(pos, bucket, model);
    const auto& alleles = evidence.snv;
    const auto total = sum_bases(evidence);
    if (total.count() < 2) return;
    std::array<int, 3> alts{};
    int next = 0;
    for (int i = 0; i < 4; ++i) {
        if (i != r) alts[next++] = i;
    }
    std::sort(alts.begin(), alts.end(), [&](int left, int right) {
        return alleles[left].mass > alleles[right].mass;
    });
    const int a = alts[0];
    const int b = alts[1];
    const auto& best = alleles[a];
    const auto& other = alleles[b];
    const auto& ref = alleles[r];
    const bool ont = model.platform == Platform::Ont;
    if (best.count() < 2 || best.mass * 8 < total.mass) return;
    const double error = ont ? 0.015 : 0.0018;
    const double strength = ont ? 22.0 : std::max(30.0, 108.0 - 2.8 * total.depth());
    double penalty = (ont ? 5.0 : 3.9) + strand_penalty(best, ref);
    if (best.anchored == 0) penalty += 1.8;
    if (ref.anchored > 5 && best.anchored * 3 < best.count()) penalty += 1.5;
    if (best.count() >= 3 && std::min(best.forward, best.reverse) == 0 && ref.count() >= 5) {
        const double opposite = static_cast<double>(best.forward ? ref.reverse : ref.forward) / ref.count();
        if (opposite >= 0.45) penalty += std::min(5.0, best.count() * (opposite - 0.25));
    }
    const auto gt = genotype(best.depth(), total.depth() - best.depth(), error, 0.50, ont ? 0.96 : 0.985,
                             strength, penalty);
    const auto two_alts = other.count() >= 2 && other.mass * 5 >= total.mass &&
                          (best.mass + other.mass) * 5 > total.mass * 4;
    if (two_alts) {
        const auto balance = genotype(other.depth(), best.depth(), error, 0.50, 0.985,
                                      strength, penalty + 0.7);
        if (balance.alt_copies == 1 && gt.alt_copies) {
            calls.push_back({pos, std::string(1, reference[pos]), {std::string(1, bases[a]), std::string(1, bases[b])},
                             1, 2, as_quality(std::min(gt.quality, balance.quality)), total.count(),
                             {ref.count(), best.count(), other.count()}});
            return;
        }
    }
    if (!gt.alt_copies) return;
    calls.push_back({pos, std::string(1, reference[pos]), {std::string(1, bases[a])},
                     gt.alt_copies - 1, 1, as_quality(gt.quality), total.count(),
                     {total.count() - best.count(), best.count()}});
}

int repeat_extent(const Gap& gap, const std::string& reference) {
    int right = gap.pos;
    if (gap.deletion) {
        while (right + gap.deletion < static_cast<int>(reference.size()) &&
               right - gap.pos < max_left_shift &&
               reference[right] == reference[right + gap.deletion]) ++right;
    } else {
        const int n = gap.insertion.size();
        while (right < static_cast<int>(reference.size()) && right - gap.pos < max_left_shift &&
               reference[right] == gap.insertion[(right - gap.pos) % n]) ++right;
    }
    return right - gap.pos;
}

Call gap_call(const Gap& gap, const std::string& reference, int copies, int quality,
              int depth, int alt_support) {
    const int anchor = gap.pos - 1;
    return {anchor, reference.substr(anchor, 1 + gap.deletion),
            {reference.substr(anchor, 1) + gap.insertion}, copies - 1, 1, quality,
            depth, {std::max(0, depth - alt_support), alt_support}};
}

#include "haplotype.hpp"

void call_gaps(const GapTally& gaps, int begin, int end, int low, const std::vector<Evidence>& pile,
               const std::string& reference, const Model& model, const std::vector<bool>& reviewed,
               std::vector<Call>& calls) {
    const bool ont = model.platform == Platform::Ont;
    for (const auto& [gap, alt] : gaps) {
        if (gap.pos <= begin || gap.pos > end || alt.count() < 2 || !dna(reference[gap.pos - 1])) continue;
        if (reviewed[gap.pos - 1 - low]) continue;
        const auto ref = sum_bases(pile[gap.pos - 1 - low]);
        const double depth = std::max(alt.depth(), ref.depth());
        if (alt.depth() * 7 < depth) continue;
        const int repeat = repeat_extent(gap, reference);
        const double error = ont ? (repeat >= 4 ? 0.095 : 0.027) : (repeat >= 5 ? 0.013 : 0.003);
        double penalty = (ont ? 5.3 : 4.6) + strand_penalty(alt, ref);
        if (alt.anchored == 0) penalty += 1.6;
        const auto gt = genotype(alt.depth(), depth - alt.depth(), error, 0.46,
                                 ont ? (repeat >= 4 ? 0.86 : 0.94) : 0.98, ont ? 23 : 25, penalty);
        if (!gt.alt_copies) continue;
        calls.push_back(gap_call(gap, reference, gt.alt_copies, as_quality(gt.quality), ref.count(), alt.count()));
    }
}

using Reads = std::vector<std::shared_ptr<const Read>>;

std::vector<Call> call_window(int begin, int end, const Reads& reads,
                              const std::string& reference, const Model& model) {
    const int low = std::max(0, begin - model.halo());
    const int high = std::min<int>(reference.size(), end + model.halo());
    std::vector<Evidence> pile(high - low);
    GapTally gaps;
    constexpr int bin_size = 192;
    std::vector<std::vector<const Read*>> by_position((high - low + bin_size - 1) / bin_size);
    for (const auto& read : reads) {
        if (read->begin >= high || read->end <= low) continue;
        pile_up(*read, low, high, reference, model, pile, gaps);
        const int first = (std::max(low, read->begin) - low) / bin_size;
        const int last = (std::min(high, read->end) - low - 1) / bin_size;
        for (int b = first; b <= last; ++b) by_position[b].push_back(read.get());
    }
    std::vector<Call> calls;
    std::vector<bool> reviewed(high - low);
    const auto markers = model.platform == Platform::Illumina ? std::vector<Marker>{}
                                                              : phase_markers(pile, low, reference);
    for (const auto& region : find_regions(gaps, pile, low, reference, model)) {
        if (region.end + 12 < begin || region.begin - 12 >= end) continue;
        std::vector<Call> local;
        const auto& bucket = by_position[((region.begin + region.end) / 2 - low) / bin_size];
        if (!call_region(region, bucket, model, reference, markers, pile, low, local)) continue;
        std::fill(reviewed.begin() + std::max(region.begin, low) - low,
                  reviewed.begin() + std::min(region.end, high) - low, true);
        for (auto& call : local) {
            if (call.pos < low || call.pos >= high) continue;
            if ((call.pos < region.begin || call.pos >= region.end) && reviewed[call.pos - low]) continue;
            const int call_end = std::min<int>(high, call.pos + call.ref.size());
            std::fill(reviewed.begin() + call.pos - low, reviewed.begin() + call_end - low, true);
            if (call.pos >= begin && call.pos < end) calls.push_back(std::move(call));
        }
    }
    for (int pos = begin; pos < end; ++pos) {
        if (reviewed[pos - low]) continue;
        call_snv(pos, pile[pos - low], by_position[(pos - low) / bin_size], reference, model, calls);
    }
    call_gaps(gaps, begin, end, low, pile, reference, model, reviewed, calls);
    std::sort(calls.begin(), calls.end(), [](const Call& a, const Call& b) {
        const auto key_a = std::tie(a.pos, a.ref, a.alt);
        const auto key_b = std::tie(b.pos, b.ref, b.alt);
        if (key_a != key_b) return key_a < key_b;
        if (a.quality != b.quality) return a.quality > b.quality;
        return std::tie(a.a, a.b) < std::tie(b.a, b.b);
    });
    calls.erase(std::unique(calls.begin(), calls.end(), [](const Call& a, const Call& b) {
        return std::tie(a.pos, a.ref, a.alt) == std::tie(b.pos, b.ref, b.alt);
    }), calls.end());
    return calls;
}

class CallPool {
public:
    using Job = std::packaged_task<std::vector<Call>()>;

    explicit CallPool(int count) {
        try {
            for (int i = 0; i < count; ++i) workers_.emplace_back(&CallPool::consume, this);
        } catch (...) {
            finish();
            throw;
        }
    }

    ~CallPool() { finish(); }

    void submit(Job job) {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            jobs_.push_back(std::move(job));
        }
        available_.notify_one();
    }

private:
    void finish() {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            ending_ = true;
        }
        available_.notify_all();
        for (auto& worker : workers_) worker.join();
    }

    void consume() {
        while (true) {
            Job job;
            {
                std::unique_lock<std::mutex> lock(mutex_);
                available_.wait(lock, [&] { return ending_ || !jobs_.empty(); });
                if (jobs_.empty()) return;
                job = std::move(jobs_.front());
                jobs_.pop_front();
            }
            job();
        }
    }

    std::vector<std::thread> workers_;
    std::deque<Job> jobs_;
    std::mutex mutex_;
    std::condition_variable available_;
    bool ending_ = false;
};

class Vcf {
public:
    Vcf(const char* path, int length) : output_(path) {
        if (!output_) throw std::runtime_error("could not create output VCF");
        output_ << "##fileformat=VCFv4.2\n"
                << "##source=StrandQuarry-0.1.0\n"
                << "##contig=<ID=chr20,length=" << length << ">\n"
                << "##FILTER=<ID=NoVariant,Description=\"No supported non-reference allele\">\n"
                << "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Diploid genotype\">\n"
                << "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n"
                << "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Read support per allele\">\n"
                << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n";
    }

    void write(const std::vector<Call>& calls) {
        for (const auto& call : calls) {
            output_ << "chr20\t" << call.pos + 1 << "\t.\t" << call.ref << '\t';
            for (std::size_t i = 0; i < call.alt.size(); ++i) {
                if (i) output_ << ',';
                output_ << call.alt[i];
            }
            output_ << '\t' << call.quality << "\tPASS\t.\tGT:DP:AD\t"
                    << call.a << '/' << call.b << ':' << call.depth << ':';
            for (std::size_t i = 0; i < call.support.size(); ++i) {
                if (i) output_ << ',';
                output_ << call.support[i];
            }
            output_ << '\n';
            ++records_;
        }
    }

    void finish(const std::string& reference) {
        if (!records_) {
            const auto first = reference.find_first_of("ACGT");
            const auto pos = first == std::string::npos ? 0 : first;
            output_ << "chr20\t" << pos + 1 << "\t.\t" << reference[pos]
                    << "\t.\t.\tNoVariant\t.\tGT\t0/0\n";
        }
        output_.close();
        if (!output_) throw std::runtime_error("error writing output VCF");
    }

private:
    std::ofstream output_;
    int records_ = 0;
};

void run(Reader reader, const char* fasta, const char* target, int workers) {
    const auto reference = load_reference(fasta);
    const int reference_length = reference.size();
    BamStream stream(reader);
    const auto [contig, platform] = bam_header(stream);
    const Model model(platform);
    const int halo = model.halo();
    Vcf vcf(target, reference_length);
    CallPool pool(workers);
    std::deque<std::future<std::vector<Call>>> pending;
    Reads active;
    int begin = -1;
    const auto output_first = [&] {
        vcf.write(pending.front().get());
        pending.pop_front();
    };
    const auto process = [&] {
        const int end = std::min(begin + window_size, reference_length);
        if (workers == 0) {
            vcf.write(call_window(begin, end, active, reference, model));
        } else {
            CallPool::Job job([begin, end, reads = active, &reference, &model] {
                return call_window(begin, end, reads, reference, model);
            });
            pending.push_back(job.get_future());
            pool.submit(std::move(job));
            if (pending.size() >= 2U * workers) output_first();
        }
        begin = end;
        // Reads spanning many windows remain shared with the workers that use them.
        active.erase(std::remove_if(active.begin(), active.end(), [&](const auto& read) {
            return read->end <= begin - halo;
        }), active.end());
    };

    while (const auto* block = stream.take(4, true)) {
        const auto size = u32(block);
        if (size < 32) throw std::runtime_error("invalid BAM alignment size");
        const auto* raw = stream.take(size);
        if (static_cast<int32_t>(u32(raw)) != contig) continue;
        auto read = parse_read(raw, size, reference_length);
        if (!read) continue;
        if (begin < 0) begin = std::max(0, read->begin - halo) / window_size * window_size;
        while (begin < reference_length && read->begin >= begin + window_size + halo) {
            if (active.empty()) {
                begin = std::max(begin, (read->begin - halo) / window_size * window_size);
                break;
            }
            process();
        }
        active.push_back(std::move(read));
    }
    while (!active.empty() && begin < reference_length) process();
    while (!pending.empty()) output_first();
    vcf.finish(reference);
}
}  // namespace

extern "C" int strandquarry(Reader reader, const char* reference, const char* output, int workers) {
    try {
        run(reader, reference, output, workers);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "StrandQuarry: " << error.what() << '\n';
        return 1;
    }
}
