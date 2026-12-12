// Local read haplotypes and diploid scoring. Included by call.cpp.
struct Region {
    int begin;
    int end;
    std::vector<std::pair<const Gap*, const Tally*>> seeds;
};

std::vector<Region> find_regions(const GapTally& gaps, const std::vector<Evidence>& pile, int low,
                                 const std::string& reference, const Model& model) {
    std::vector<Region> regions;
    const bool ont = model.platform == Platform::Ont;
    for (const auto& [gap, alt] : gaps) {
        if (gap.pos <= low || !dna(reference[gap.pos - 1])) continue;
        const auto depth = sum_bases(pile[gap.pos - 1 - low]).depth();
        const bool sparse_short = model.platform == Platform::Illumina && depth <= 14.0;
        const bool long_allele = gap.deletion >= 2 || gap.insertion.size() >= 2;
        if (alt.count() < (ont ? 3 : 2) &&
            !(sparse_short && long_allele && alt.anchored && alt.mass >= 12)) continue;
        const int right_shift = repeat_extent(gap, reference);
        const double floor = ont ? (right_shift >= 4 ? 0.16 : 0.125) : 0.075;
        if (alt.depth() < floor * depth) continue;

        const int begin = gap.pos - 1;
        const int end = std::min<int>(reference.size(),
                                      gap.pos + std::max(1, gap.deletion) + right_shift);
        const int width_limit = model.platform == Platform::Illumina ? 126 : 176;
        if (!regions.empty() && begin <= regions.back().end + 6 &&
            end - regions.back().begin <= width_limit) {
            auto& region = regions.back();
            region.end = std::max(region.end, end);
            region.seeds.emplace_back(&gap, &alt);
        } else {
            regions.push_back({begin, end, {{&gap, &alt}}});
        }
    }
    return regions;
}

enum class Anchors { Both, Left, Right };

struct Fragment {
    uint64_t name;
    std::string sequence;
    float weight;
    int strand;
    int mapq;
    int edge_quality;
    Anchors anchors;
    const Read* read;
};

struct Marker {
    int pos;
    int ref;
    int alt;
};

std::vector<Marker> phase_markers(const std::vector<Evidence>& pile, int low,
                                  const std::string& reference) {
    std::vector<Marker> markers;
    for (std::size_t j = 0; j < pile.size(); ++j) {
        const int pos = low + j;
        const int ref = base_index(reference[pos]);
        if (ref == 4) continue;
        const auto& alleles = pile[j].snv;
        const auto& r = alleles[ref];
        if (r.anchored < 4 || !r.forward || !r.reverse) continue;
        const auto total = sum_bases(pile[j]);
        if (r.mass * 10 < total.mass * 3 || r.mass * 10 > total.mass * 7) continue;
        for (int alt = 0; alt < 4; ++alt) {
            const auto& a = alleles[alt];
            if (alt == ref || a.anchored < 4 || !a.forward || !a.reverse) continue;
            if (a.mass * 10 < total.mass * 3 || (r.mass + a.mass) * 10 < total.mass * 9) continue;
            markers.push_back({pos, ref, alt});
            break;
        }
    }
    return markers;
}

int marker_allele(const Fragment& fragment, const Marker& marker, bool ont) {
    const auto& read = *fragment.read;
    if (read.mapq < 10 || marker.pos < read.begin + 20 || marker.pos + 20 >= read.end) return -1;
    const int query = query_at(read, marker.pos);
    if (query < 0 || read.quality(query) < (ont ? 9 : 13)) return -1;
    const int base = read.base(query);
    if (base == marker.ref) return 0;
    if (base == marker.alt) return 1;
    return -1;
}

struct ReadPhase {
    std::vector<int> group;
    float confidence = 0;
};

ReadPhase read_phase(const std::vector<Fragment>& fragments, const std::vector<Marker>& markers,
                     const Region& region, bool ont) {
    if (markers.empty() || fragments.size() < 10) return {};
    constexpr int marker_distance = 1500;
    constexpr int margin = 21;
    const auto bound = [&](int pos) {
        return std::lower_bound(markers.begin(), markers.end(), pos,
                                [](const Marker& marker, int p) { return marker.pos < p; });
    };
    auto left = bound(region.begin - margin);
    auto right = bound(region.end + margin);
    std::vector<std::vector<int>> assignments;
    int best = -1;
    int best_score = 0;
    for (int i = 0; i < 8; ++i) {
        const int dl = left == markers.begin() ? INT32_MAX : region.begin - (left - 1)->pos;
        const int dr = right == markers.end() ? INT32_MAX : right->pos - region.end;
        if (std::min(dl, dr) > marker_distance) break;
        const auto& marker = dl <= dr ? *--left : *right++;
        std::vector<int> labels;
        labels.reserve(fragments.size());
        std::array<int, 2> count{};
        for (const auto& fragment : fragments) {
            const int allele = marker_allele(fragment, marker, ont);
            labels.push_back(allele);
            if (allele >= 0) ++count[allele];
        }
        if (std::min(count[0], count[1]) < 4 || std::min(count[0], count[1]) * 5 < count[0] + count[1]) {
            continue;
        }
        const int score = 2 * std::min(count[0], count[1]) + count[0] + count[1];
        if (score > best_score) {
            best_score = score;
            best = assignments.size();
        }
        assignments.push_back(std::move(labels));
    }
    if (best < 0) return {};

    const auto& first = assignments[best];
    std::vector<int> votes(first.size());
    for (std::size_t j = 0; j < first.size(); ++j) {
        if (first[j] >= 0) votes[j] = 2 * first[j] - 1;
    }
    int corroborating = 0;
    for (std::size_t i = 0; i < assignments.size(); ++i) {
        if (static_cast<int>(i) == best) continue;
        int agree = 0;
        int disagree = 0;
        for (std::size_t j = 0; j < first.size(); ++j) {
            if (first[j] < 0 || assignments[i][j] < 0) continue;
            if (first[j] == assignments[i][j]) ++agree;
            else ++disagree;
        }
        if (std::max(agree, disagree) < 6 || std::min(agree, disagree) * 7 > std::max(agree, disagree)) {
            continue;
        }
        ++corroborating;
        const int direction = agree > disagree ? 1 : -1;
        for (std::size_t j = 0; j < first.size(); ++j) {
            if (assignments[i][j] >= 0) votes[j] += direction * (2 * assignments[i][j] - 1);
        }
    }
    for (int& vote : votes) vote = vote < 0 ? 0 : vote > 0 ? 1 : -1;
    return {std::move(votes), corroborating ? 0.965f : 0.90f};
}

bool extract_fragment(const Read& read, int left, int right, bool partials, const Model& model,
                      std::string_view reference, Fragment& fragment) {
    int start = read.begin <= left ? query_at(read, left) : -1;
    int stop = read.end > right ? query_at(read, right) + 1 : 0;
    const bool anchored_left = start >= read.query_begin + 1;
    const bool anchored_right = stop > 0 && stop <= read.query_end - 1;
    if (!anchored_left && !anchored_right) return false;
    if (!anchored_left || !anchored_right) {
        if (!partials) return false;
        if (!anchored_left && read.begin + 3 < left) return false;
        if (!anchored_right && read.end - 3 > right) return false;
    }
    if (!anchored_left) start = read.query_begin + 2;
    if (!anchored_right) stop = read.query_end - 2;
    if (stop - start < (anchored_left && anchored_right ? 8 : 12) ||
        stop - start > right - left + 1 + max_indel * 2) return false;

    int left_matches = 0;
    int right_matches = 0;
    for (int i = 0; i < 4; ++i) {
        left_matches += bases[read.base(start + i)] == reference[left + i];
        right_matches += bases[read.base(stop - 1 - i)] == reference[right - i];
    }
    const int minimum = model.platform == Platform::Ont ? 1 : 2;
    if ((anchored_left && left_matches < minimum) || (anchored_right && right_matches < minimum)) return false;

    fragment.name = read.name;
    fragment.read = &read;
    fragment.strand = read.strand();
    fragment.mapq = read.mapq;
    fragment.anchors = anchored_left && anchored_right ? Anchors::Both :
                       anchored_left ? Anchors::Left : Anchors::Right;
    const bool full = fragment.anchors == Anchors::Both;
    fragment.edge_quality = full ? 16 + 4 * std::min(left_matches, right_matches) +
                                   std::min({16, start - read.query_begin, read.query_end - stop})
                                 : (anchored_left ? left_matches : right_matches);
    const int mq = std::min(60, read.mapq);
    const int mid = (start + stop) / 2;
    const int base_weight = model.base_weight[mq][read.quality(mid)];
    fragment.weight = (3 * model.map_weight[mq] + base_weight) / 64.0f * (full ? 1.0f : 0.78f);
    fragment.sequence.reserve(stop - start);
    for (int i = start; i < stop; ++i) fragment.sequence.push_back(bases[read.base(i)]);
    if (fragment.anchors == Anchors::Right) std::reverse(fragment.sequence.begin(), fragment.sequence.end());
    return true;
}

std::vector<Fragment> fragments_at(const std::vector<const Read*>& reads, int left, int right,
                                   bool partials, const Model& model, const std::string& reference) {
    std::vector<Fragment> fragments;
    fragments.reserve(std::min<std::size_t>(reads.size(), 128));
    std::unordered_map<uint64_t, std::size_t> used;
    for (const Read* read : reads) {
        Fragment fragment{};
        if (!extract_fragment(*read, left, right, partials, model, reference, fragment)) continue;
        auto [iter, inserted] = used.emplace(fragment.name, fragments.size());
        if (inserted) {
            fragments.push_back(std::move(fragment));
        } else {
            auto& previous = fragments[iter->second];
            if (std::tie(fragment.edge_quality, fragment.mapq) >
                std::tie(previous.edge_quality, previous.mapq)) {
                previous = std::move(fragment);
            }
        }
    }
    constexpr int max_fragments = 144;
    if (fragments.size() > max_fragments) {
        std::nth_element(fragments.begin(), fragments.begin() + max_fragments, fragments.end(),
                         [](const Fragment& a, const Fragment& b) { return a.name < b.name; });
        fragments.resize(max_fragments);
    }
    return fragments;
}

template<typename Word>
int bit_distance(std::string_view pattern, std::string_view query, bool free_end) {
    std::array<Word, 5> masks{};
    Word bit = 1;
    for (char c : pattern) {
        masks[base_index(c)] |= bit;
        bit <<= 1;
    }
    const Word final_bit = Word{1} << (pattern.size() - 1);
    Word increasing = ~Word{0};
    Word decreasing = 0;
    int distance = pattern.size();
    int best = distance;
    for (char c : query) {
        const Word equality = masks[base_index(c)];
        const Word diagonal = (((equality & increasing) + increasing) ^ increasing) | equality;
        Word up = decreasing | ~(diagonal | increasing);
        Word down = increasing & diagonal;
        distance += (up & final_bit) != 0;
        distance -= (down & final_bit) != 0;
        up = (up << 1) | 1;
        down <<= 1;
        const Word match = equality | decreasing;
        increasing = down | ~(match | up);
        decreasing = up & match;
        if (free_end) best = std::min(best, distance);
    }
    return free_end ? best : distance;
}

int edit_distance(std::string_view a, std::string_view b, bool free_end = false) {
    while (!a.empty() && !b.empty() && a.front() == b.front()) {
        a.remove_prefix(1);
        b.remove_prefix(1);
    }
    while (!free_end && !a.empty() && !b.empty() && a.back() == b.back()) {
        a.remove_suffix(1);
        b.remove_suffix(1);
    }
    if (!free_end && a.size() > b.size()) std::swap(a, b);
    if (a.empty()) return free_end ? 0 : b.size();
    if (a.size() <= 64) return bit_distance<uint64_t>(a, b, free_end);
    if (a.size() <= 128) return bit_distance<__uint128_t>(a, b, free_end);
    std::vector<int> row(a.size() + 1);
    for (std::size_t i = 1; i < row.size(); ++i) row[i] = i;
    int best = a.size();
    for (char c : b) {
        int diagonal = row[0]++;
        for (std::size_t i = 1; i < row.size(); ++i) {
            const int previous = row[i];
            row[i] = std::min({diagonal + (c != a[i - 1]), row[i - 1] + 1, previous + 1});
            diagonal = previous;
        }
        if (free_end) best = std::min(best, row.back());
    }
    return free_end ? best : row.back();
}

struct Haplotype {
    std::string seq;
    std::string reversed;
    double penalty = 0;
};

struct NearbySnv {
    int pos;
    char base;
    uint32_t mass;
};

std::vector<NearbySnv> nearby_snvs(const std::vector<Evidence>& pile, int low, int left,
                                   std::string_view ref, Platform platform) {
    std::vector<NearbySnv> sites;
    if (platform == Platform::Illumina) return sites;
    for (int offset = 2; offset + 2 < static_cast<int>(ref.size()); ++offset) {
        const int i = left + offset - low;
        if (i < 0 || i >= static_cast<int>(pile.size())) continue;
        const int ref_index = base_index(ref[offset]);
        if (ref_index >= 4) continue;
        const auto depth = sum_bases(pile[i]).mass;
        for (int j = 0; j < 4; ++j) {
            const auto& alt = pile[i].snv[j];
            if (j == ref_index || alt.count() < 3 || alt.anchored < 2 || alt.mass * 4 < depth) continue;
            sites.push_back({left + offset, bases[j], alt.mass});
        }
    }
    std::stable_sort(sites.begin(), sites.end(), [](const NearbySnv& a, const NearbySnv& b) {
        return a.mass > b.mass;
    });
    if (sites.size() > 3) sites.resize(3);
    return sites;
}

std::vector<Haplotype> make_haplotypes(const Region& region, int left, std::string_view ref,
                                       const std::vector<Fragment>& fragments, const Model& model,
                                       const std::vector<NearbySnv>& substitutions) {
    std::vector<Haplotype> haplotypes{{std::string(ref), std::string(ref.rbegin(), ref.rend()), 0}};
    const auto add = [&](std::string seq, double penalty) {
        if (seq.size() < 8 || seq.find('N') != std::string::npos) return;
        if (std::none_of(haplotypes.begin(), haplotypes.end(), [&](const Haplotype& h) { return h.seq == seq; })) {
            std::string reversed(seq.rbegin(), seq.rend());
            haplotypes.push_back({std::move(seq), std::move(reversed), penalty});
        }
    };

    std::map<std::string_view, double> counts;
    for (const auto& fragment : fragments) {
        if (fragment.anchors == Anchors::Both) counts[fragment.sequence] += fragment.weight;
    }
    std::vector<std::pair<std::string_view, double>> ordered(counts.begin(), counts.end());
    std::sort(ordered.begin(), ordered.end(), [](const auto& a, const auto& b) {
        if (a.second != b.second) return a.second > b.second;
        return a.first < b.first;
    });
    int remaining = model.platform == Platform::Ont ? 5 : 7;
    for (const auto& [seq, mass] : ordered) {
        if (mass < 1.15 || remaining == 0) break;
        const auto prev_size = haplotypes.size();
        add(std::string(seq), 0.35);
        if (haplotypes.size() > prev_size) --remaining;
    }

    auto seeds = region.seeds;
    std::stable_sort(seeds.begin(), seeds.end(), [](const auto& a, const auto& b) {
        return a.second->mass > b.second->mass;
    });
    remaining = model.platform == Platform::Ont ? 8 : 6;
    for (const auto& [gap, tally] : seeds) {
        if (!remaining) break;
        if (gap->pos < left || gap->pos + gap->deletion > left + static_cast<int>(ref.size())) continue;
        std::string seq(ref);
        seq.replace(gap->pos - left, gap->deletion, gap->insertion);
        const auto prev_size = haplotypes.size();
        add(std::move(seq), tally->count() > 3 ? 0 : 0.3);
        if (haplotypes.size() > prev_size) --remaining;
    }
    remaining = 4;
    for (const auto& snv : substitutions) {
        std::string modified(ref);
        modified[snv.pos - left] = snv.base;
        add(modified, 0.3);
        if (remaining <= 0) continue;
        for (const auto& [gap, tally] : seeds) {
            if (tally->count() < 3 || gap->pos < left ||
                gap->pos + gap->deletion > left + static_cast<int>(ref.size()) ||
                (snv.pos >= gap->pos && snv.pos < gap->pos + gap->deletion)) continue;
            std::string combined = modified;
            combined.replace(gap->pos - left, gap->deletion, gap->insertion);
            const auto prev_size = haplotypes.size();
            add(std::move(combined), 0.4);
            if (haplotypes.size() > prev_size && --remaining == 0) break;
        }
    }
    return haplotypes;
}

int longest_run(std::string_view seq) {
    int best = 0;
    int run = 0;
    char previous = 0;
    for (char c : seq) {
        run = c == previous ? run + 1 : 1;
        best = std::max(best, run);
        previous = c;
    }
    return best;
}

struct Run {
    int begin = 0;
    int length = 0;
    char base = 'N';
};

Run repeat_model(const Region& region, int left, std::string_view ref) {
    Run selected;
    uint32_t support = 0;
    for (const auto& [gap, tally] : region.seeds) {
        const int offset = gap->pos - left;
        if (offset <= 0 || offset >= static_cast<int>(ref.size()) || tally->mass <= support) continue;
        const std::string_view changed = gap->deletion ? ref.substr(offset, gap->deletion)
                                                       : std::string_view(gap->insertion);
        if (changed.empty()) continue;
        const char base = changed.front();
        if (changed.find_first_not_of(base) != changed.npos) continue;
        int first = offset;
        int last = offset;
        while (first > 0 && ref[first - 1] == base) --first;
        while (last < static_cast<int>(ref.size()) && ref[last] == base) ++last;
        if (last - first < 4) continue;
        selected = {first, last - first, base};
        support = tally->mass;
    }
    return selected;
}

Run locate_run(std::string_view sequence, const Run& expected) {
    Run nearest;
    int best_score = INT32_MAX;
    const int n = sequence.size();
    for (int begin = std::max(1, expected.begin - 5); begin <= std::min(n - 2, expected.begin + 5); ++begin) {
        if (sequence[begin] != expected.base || sequence[begin - 1] == expected.base) continue;
        int end = begin + 1;
        while (end < n && sequence[end] == expected.base) ++end;
        if (end == n) continue;
        const int score = 3 * std::abs(begin - expected.begin) - std::min(8, end - begin);
        if (score < best_score) {
            best_score = score;
            nearest = {begin, end - begin, expected.base};
        }
    }
    return nearest;
}

double run_length_cost(int haplotype, int observed) {
    const double excess = std::max(0, haplotype - 4);
    const double deletion = std::min(0.47, 0.045 + 0.041 * excess);
    const double insertion = std::min(0.14, 0.023 + 0.013 * excess);
    const double tail = std::min(0.53, 0.28 + 0.020 * excess);
    const int shift = observed - haplotype;
    if (shift == 0) return -std::log1p(-deletion - insertion);
    return -std::log((shift < 0 ? deletion : insertion) * (1.0 - tail)) -
           (std::abs(shift) - 1) * std::log(tail);
}

double repeat_cost(std::string_view haplotype, const Run& h, std::string_view fragment, const Run& f,
                   double generic_cost) {
    if (!h.length || !f.length) return generic_cost;
    const int left = edit_distance(haplotype.substr(0, h.begin), fragment.substr(0, f.begin));
    const int right = edit_distance(haplotype.substr(h.begin + h.length), fragment.substr(f.begin + f.length));
    if (left + right > 5) return generic_cost;
    return 3.35 * (left + right) + run_length_cost(h.length, f.length);
}

struct LocalGenotype {
    int first = 0;
    int second = 0;
    double quality = 0;
    std::vector<int> support;
};

LocalGenotype pick_haplotypes(const std::vector<Haplotype>& haplotypes, const std::vector<Fragment>& fragments,
                              const Region& region, int start, const Model& model, const ReadPhase& phase) {
    const int n = haplotypes.size();
    const int k = fragments.size();
    const bool ont = model.platform == Platform::Ont;
    const bool hifi = model.platform == Platform::Hifi;
    const int run = longest_run(haplotypes[0].seq);
    const double unit_cost = ont ? (run >= 7 ? 2.12 : run >= 5 ? 2.65 : 3.40)
                                 : (run >= 8 ? 3.95 : hifi ? 4.65 : 5.10);
    const Run repeat = ont ? repeat_model(region, start, haplotypes[0].seq) : Run{};
    std::vector<Run> haplotype_runs;
    if (repeat.length) {
        for (const auto& haplotype : haplotypes) {
            haplotype_runs.push_back(locate_run(haplotype.seq, repeat));
        }
    }
    std::vector<std::vector<float>> likelihood(n, std::vector<float>(k));
    std::vector<float> weights(k);
    std::vector<Tally> support(n);
    std::vector<double> costs(n);
    for (int j = 0; j < k; ++j) {
        const auto& fragment = fragments[j];
        const Run fragment_run = repeat.length ? locate_run(fragment.sequence, repeat) : Run{};
        int nearest = INT32_MAX;
        double best_cost = 1e6;
        double second_cost = 1e6;
        int winner = -1;
        for (int i = 0; i < n; ++i) {
            const auto& haplotype = haplotypes[i];
            const int d = fragment.anchors == Anchors::Both ? edit_distance(haplotype.seq, fragment.sequence) :
                          edit_distance(fragment.sequence, fragment.anchors == Anchors::Left ?
                                        haplotype.seq : haplotype.reversed, true);
            nearest = std::min(nearest, d);
            double cost = unit_cost * d;
            if (fragment_run.length) {
                cost = repeat_cost(haplotype.seq, haplotype_runs[i], fragment.sequence, fragment_run, cost);
            }
            costs[i] = cost;
            if (cost < best_cost) {
                second_cost = best_cost;
                best_cost = cost;
                winner = i;
            } else {
                second_cost = std::min(second_cost, cost);
            }
        }
        const bool poor = nearest > (ont ? 4 : 2) &&
                          nearest * 16 > static_cast<int>(fragment.sequence.size());
        weights[j] = fragment.weight * (poor ? 0.48f : 1.0f);
        if (second_cost - best_cost > 0.20 && !poor) {
            support[winner].add(std::max(1, static_cast<int>(weights[j] * 16)),
                                fragment.strand, fragment.mapq);
        }
        for (int i = 0; i < n; ++i) {
            likelihood[i][j] = std::exp(-std::min(ont ? 4.4 : 5.2, costs[i] - best_cost));
        }
    }
    const auto log_likelihood = [&](int a, int b) {
        double result = 0;
        double phased = 0;
        double flipped = 0;
        const bool linked = a != b && !phase.group.empty();
        for (int j = 0; j < k; ++j) {
            const float x = likelihood[a][j];
            const float y = likelihood[b][j];
            const double unlinked = weights[j] * std::log(0.5f * (x + y));
            result += unlinked;
            if (linked) {
                if (phase.group[j] < 0) {
                    phased += unlinked;
                    flipped += unlinked;
                } else {
                    const float p = phase.group[j] == 0 ? phase.confidence : 1.0f - phase.confidence;
                    phased += weights[j] * std::log(p * x + (1.0f - p) * y);
                    flipped += weights[j] * std::log((1.0f - p) * x + p * y);
                }
            }
        }
        return linked ? std::max(result, std::max(phased, flipped) - 1.5) : result;
    };
    const auto no_variant = log_likelihood(0, 0);
    double best = no_variant;
    LocalGenotype gt;
    const int min_support = ont ? 3 : 2;
    std::vector<double> priors(n);
    for (int i = 1; i < n; ++i) {
        const auto& t = support[i];
        const double base_prior = ont ? 5.2 : (k < 14 && run < 9 ? 3.35 : 4.05);
        priors[i] = base_prior + haplotypes[i].penalty + strand_penalty(t, support[0]);
        if (!t.anchored) priors[i] += 1.45;
        if (k >= 12 && t.count() == 2 && region.seeds.size() > 1) priors[i] += 0.5;
    }
    for (int a = 0; a < n; ++a) {
        if (a && support[a].count() < min_support) continue;
        for (int b = std::max(1, a); b < n; ++b) {
            if (support[b].count() < min_support) continue;
            double prior = priors[b];
            if (a == b) prior += 0.8;
            else if (a) prior += priors[a] * 0.63;
            const double score = log_likelihood(a, b) - prior;
            if (score <= best) continue;
            best = score;
            gt.first = a;
            gt.second = b;
        }
    }
    gt.quality = (best - no_variant) * 4.343;
    gt.support.resize(n);
    for (int i = 0; i < n; ++i) {
        gt.support[i] = support[i].count();
    }
    return gt;
}

struct Edit {
    int pos;
    int length;
    std::string sequence;

    int padded_begin() const { return (length == 0 || sequence.empty()) ? pos - 1 : pos; }
    int end() const { return pos + length; }
};

std::vector<Edit> haplotype_edits(std::string_view ref, std::string_view alt, int position) {
    if (ref == alt) return {};
    const int m = ref.size();
    const int n = alt.size();
    constexpr int inf = 1 << 20;
    constexpr int gap_open = 6;
    constexpr int gap_extend = 1;
    constexpr int mismatch = 4;
    enum State { Match, Insertion, Deletion };
    struct Cell {
        std::array<int, 3> cost{inf, inf, inf};
        std::array<State, 3> from{Match, Match, Match};
    };
    std::vector<Cell> matrix((m + 1) * (n + 1));
    const auto at = [&](int i, int j) -> Cell& { return matrix[i * (n + 1) + j]; };
    at(0, 0).cost[Match] = 0;
    for (int i = 1; i <= m; ++i) {
        at(i, 0).cost[Deletion] = gap_open + (i - 1) * gap_extend;
        at(i, 0).from[Deletion] = i == 1 ? Match : Deletion;
    }
    for (int j = 1; j <= n; ++j) {
        at(0, j).cost[Insertion] = gap_open + (j - 1) * gap_extend;
        at(0, j).from[Insertion] = j == 1 ? Match : Insertion;
    }
    for (int i = 1; i <= m; ++i) {
        for (int j = 1; j <= n; ++j) {
            auto& cell = at(i, j);
            const auto& previous = at(i - 1, j - 1).cost;
            const auto best = std::min_element(previous.begin(), previous.end());
            cell.cost[Match] = *best + (ref[i - 1] == alt[j - 1] ? 0 : mismatch);
            cell.from[Match] = static_cast<State>(best - previous.begin());

            const auto& prev_left = at(i, j - 1).cost;
            const int insertion_start = prev_left[Match] + gap_open;
            const int insertion_extend = prev_left[Insertion] + gap_extend;
            cell.cost[Insertion] = std::min(insertion_start, insertion_extend);
            cell.from[Insertion] = insertion_start < insertion_extend ? Match : Insertion;

            const auto& prev_above = at(i - 1, j).cost;
            const int deletion_start = prev_above[Match] + gap_open;
            const int deletion_extend = prev_above[Deletion] + gap_extend;
            cell.cost[Deletion] = std::min(deletion_start, deletion_extend);
            cell.from[Deletion] = deletion_start < deletion_extend ? Match : Deletion;
        }
    }

    const auto& last = at(m, n).cost;
    State state = static_cast<State>(std::min_element(last.begin(), last.end()) - last.begin());
    int i = m;
    int j = n;
    std::vector<State> path;
    while (i > 0 || j > 0) {
        path.push_back(state);
        const State previous = at(i, j).from[state];
        if (state != Insertion) --i;
        if (state != Deletion) --j;
        state = previous;
    }

    std::vector<Edit> edits;
    for (auto step = path.rbegin(); step != path.rend();) {
        if (*step == Match) {
            if (ref[i] != alt[j]) edits.push_back({position + i, 1, std::string(1, alt[j])});
            ++i;
            ++j;
            ++step;
        } else if (*step == Insertion) {
            const int start = j;
            do {
                ++j;
                ++step;
            } while (step != path.rend() && *step == Insertion);
            edits.push_back({position + i, 0, std::string(alt.substr(start, j - start))});
        } else {
            const int start = i;
            do {
                ++i;
                ++step;
            } while (step != path.rend() && *step == Deletion);
            edits.push_back({position + start, i - start, {}});
        }
    }
    return edits;
}

std::string apply_edits(const std::string& reference, int begin, int end,
                        const std::vector<Edit>& edits, std::size_t first, std::size_t last) {
    std::string result;
    int copied = begin;
    for (std::size_t i = first; i < last; ++i) {
        const auto& e = edits[i];
        result.append(reference, copied, e.pos - copied);
        result.append(e.sequence);
        copied = e.end();
    }
    result.append(reference, copied, end - copied);
    return result;
}

bool emit_local(const LocalGenotype& gt, const std::vector<Haplotype>& haplotypes, const std::string& reference,
                int left, int fragment_count, std::vector<Call>& calls) {
    const auto& ref = haplotypes[0].seq;
    std::array<std::vector<Edit>, 2> edits;
    edits[0] = haplotype_edits(ref, haplotypes[gt.first].seq, left);
    edits[1] = gt.first == gt.second ? edits[0] : haplotype_edits(ref, haplotypes[gt.second].seq, left);
    for (const auto& haplotype : edits) {
        for (const auto& e : haplotype) {
            if (e.length > max_indel || e.sequence.size() > max_indel) return false;
        }
    }
    std::array<std::size_t, 2> first{};
    const std::array<int, 2> count{gt.support[gt.first], gt.support[gt.second]};
    // Combine edits that share reference bases or an indel's padding base.
    while (first[0] < edits[0].size() || first[1] < edits[1].size()) {
        int begin = INT32_MAX;
        for (int i = 0; i < 2; ++i) {
            if (first[i] < edits[i].size()) begin = std::min(begin, edits[i][first[i]].padded_begin());
        }
        begin = std::max(0, begin);
        int end = begin + 1;
        auto last = first;
        bool extended;
        do {
            extended = false;
            for (int i = 0; i < 2; ++i) {
                while (last[i] < edits[i].size() && edits[i][last[i]].padded_begin() < end) {
                    const int new_end = edits[i][last[i]++].end();
                    if (new_end > end) {
                        end = new_end;
                        extended = true;
                    }
                }
            }
        } while (extended);

        auto r = reference.substr(begin, end - begin);
        auto a = apply_edits(reference, begin, end, edits[0], first[0], last[0]);
        auto b = apply_edits(reference, begin, end, edits[1], first[1], last[1]);
        first = last;
        while (r.size() > 1 && a.size() > 1 && b.size() > 1 &&
               r.back() == a.back() && r.back() == b.back()) {
            r.pop_back();
            a.pop_back();
            b.pop_back();
        }
        std::size_t prefix = 0;
        while (prefix + 1 < std::min({r.size(), a.size(), b.size()}) &&
               r[prefix] == a[prefix] && r[prefix] == b[prefix]) ++prefix;
        r.erase(0, prefix);
        a.erase(0, prefix);
        b.erase(0, prefix);
        begin += prefix;
        if (r.empty() || a.empty() || b.empty() || (a == r && b == r)) continue;
        if (a.find_first_not_of("ACGTN") != std::string::npos ||
            b.find_first_not_of("ACGTN") != std::string::npos) continue;
        if (a == r || b == r || a == b) {
            const bool homozygous = a == b;
            const bool first_is_ref = a == r;
            const int supporting = first_is_ref ? count[1] : count[0];
            calls.push_back({begin, std::move(r), {first_is_ref ? std::move(b) : std::move(a)},
                             homozygous ? 1 : 0, 1, as_quality(gt.quality), fragment_count,
                             {homozygous ? 0 : (first_is_ref ? count[0] : count[1]), supporting}});
        } else {
            calls.push_back({begin, std::move(r), {std::move(a), std::move(b)}, 1, 2,
                             as_quality(gt.quality), fragment_count, {0, count[0], count[1]}});
        }
    }
    return true;
}

bool call_region(const Region& region, const std::vector<const Read*>& reads, const Model& model,
                 const std::string& reference, const std::vector<Marker>& markers,
                 const std::vector<Evidence>& pile, int pile_begin, std::vector<Call>& calls) {
    if (region.end - region.begin > (model.platform == Platform::Illumina ? 126 : 176)) return false;
    const int flank = model.platform == Platform::Illumina ? 7 : 9;
    int left = std::max(0, region.begin - flank);
    int right = std::min<int>(reference.size(), region.end + flank);
    const bool allow_partial = model.platform == Platform::Illumina;
    auto fragments = fragments_at(reads, left, right - 1, allow_partial, model, reference);
    const auto full_count = std::count_if(fragments.begin(), fragments.end(), [](const Fragment& f) {
        return f.anchors == Anchors::Both;
    });
    if (full_count < 6) {
        left = std::max(0, region.begin - 4);
        right = std::min<int>(reference.size(), region.end + 4);
        fragments = fragments_at(reads, left, right - 1, allow_partial, model, reference);
    }
    if (full_count >= 12) {
        fragments.erase(std::remove_if(fragments.begin(), fragments.end(), [](const Fragment& f) {
            return f.anchors != Anchors::Both;
        }), fragments.end());
    } else if (region.end - region.begin >= 25) {
        fragments.erase(std::remove_if(fragments.begin(), fragments.end(), [&](const Fragment& f) {
            if (f.anchors == Anchors::Left) return f.read->end <= region.end + 1;
            if (f.anchors == Anchors::Right) return f.read->begin >= region.begin - 1;
            return false;
        }), fragments.end());
    }
    if (fragments.size() < 3) return false;
    const auto ref = std::string_view(reference).substr(left, right - left);
    const auto substitutions = nearby_snvs(pile, pile_begin, left, ref, model.platform);
    const auto haplotypes = make_haplotypes(region, left, ref, fragments, model, substitutions);
    const auto phase = read_phase(fragments, markers, region, model.platform == Platform::Ont);
    const auto gt = pick_haplotypes(haplotypes, fragments, region, left, model, phase);
    return emit_local(gt, haplotypes, reference, left, fragments.size(), calls);
}
