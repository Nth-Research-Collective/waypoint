#pragma once

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <vector>

namespace wp {

constexpr size_t MAX_SEQ_LEN = 1000000;

struct FastaRecord {
    std::string name;
    std::string seq;
};

struct InputPair {
    std::string id;
    std::string a;
    std::string b;
};

inline bool is_regular_file(const std::string& path) {
    struct stat st {};
    return ::stat(path.c_str(), &st) == 0 && S_ISREG(st.st_mode);
}

inline bool normalize_and_validate_seq(
    const std::string& raw,
    std::string& out,
    const std::string& label,
    std::string& err) {
    out.clear();
    out.reserve(raw.size());
    size_t base_pos = 0;
    for (unsigned char ch : raw) {
        if (ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n') continue;
        ++base_pos;
        char u = static_cast<char>(std::toupper(ch));
        if (u != 'A' && u != 'C' && u != 'G' && u != 'T' && u != 'N') {
            std::ostringstream oss;
            oss << label << ": unsupported character '";
            if (ch >= 32 && ch < 127) {
                oss << static_cast<char>(ch);
            } else {
                char hex[16];
                std::snprintf(hex, sizeof(hex), "\\x%02x", static_cast<unsigned>(ch));
                oss << hex;
            }
            oss << "' at 1-based base position " << base_pos
                << " (only A, C, G, T, N case-insensitive are supported; IUPAC ambiguity codes and gap symbols are rejected)";
            err = oss.str();
            return false;
        }
        if (out.size() >= MAX_SEQ_LEN) {
            std::ostringstream oss;
            oss << label << ": sequence length exceeds v0.1.0 limit of " << MAX_SEQ_LEN << " bp";
            err = oss.str();
            return false;
        }
        out.push_back(u);
    }
    return true;
}

inline bool parse_fasta_file(
    const std::string& path,
    std::vector<FastaRecord>& records,
    std::string& err) {
    records.clear();
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        err = "cannot open FASTA file: " + path;
        return false;
    }

    std::string line;
    bool in_record = false;
    size_t line_no = 0;
    FastaRecord cur;
    size_t base_pos = 0;

    while (std::getline(in, line)) {
        ++line_no;
        if (!line.empty() && line.back() == '\r') line.pop_back();

        bool all_ws = true;
        for (unsigned char ch : line) {
            if (ch != ' ' && ch != '\t') { all_ws = false; break; }
        }
        if (all_ws) continue;

        if (line[0] == '>') {
            if (in_record) {
                records.push_back(std::move(cur));
                cur = FastaRecord{};
            }
            in_record = true;
            base_pos = 0;
            size_t p = 1;
            while (p < line.size() && (line[p] == ' ' || line[p] == '\t')) ++p;
            size_t q = p;
            while (q < line.size() && line[q] != ' ' && line[q] != '\t') ++q;
            if (q > p) {
                cur.name = line.substr(p, q - p);
            } else {
                cur.name = "record_" + std::to_string(records.size() + 1);
            }
            continue;
        }

        if (!in_record) {
            std::ostringstream oss;
            oss << path << ":" << line_no
                << ": expected FASTA header starting with '>' (FASTQ or raw unheadered text is not supported)";
            err = oss.str();
            return false;
        }

        for (unsigned char ch : line) {
            if (ch == ' ' || ch == '\t') continue;
            ++base_pos;
            char u = static_cast<char>(std::toupper(ch));
            if (u != 'A' && u != 'C' && u != 'G' && u != 'T' && u != 'N') {
                std::ostringstream oss;
                oss << path << " (record '" << cur.name << "', line " << line_no
                    << ", base " << base_pos << "): unsupported character '";
                if (ch >= 32 && ch < 127) {
                    oss << static_cast<char>(ch);
                } else {
                    char hex[16];
                    std::snprintf(hex, sizeof(hex), "\\x%02x", static_cast<unsigned>(ch));
                    oss << hex;
                }
                oss << "' (only A, C, G, T, N case-insensitive are supported; IUPAC ambiguity codes and gap symbols are rejected)";
                err = oss.str();
                return false;
            }
            if (cur.seq.size() >= MAX_SEQ_LEN) {
                std::ostringstream oss;
                oss << path << " (record '" << cur.name
                    << "'): sequence length exceeds v0.1.0 limit of " << MAX_SEQ_LEN << " bp";
                err = oss.str();
                return false;
            }
            cur.seq.push_back(u);
        }
    }

    if (in_record) {
        records.push_back(std::move(cur));
    }
    if (records.empty()) {
        err = path + ": no FASTA record found";
        return false;
    }
    return true;
}

inline bool is_header_col0(const std::string& s) {
    std::string lo = s;
    for (char& c : lo) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return lo == "id" || lo == "pair_id" || lo == "name" || lo == "seq_a" ||
           lo == "seq1" || lo == "query" || lo == "a" || lo == "fasta_a" || lo == "path_a";
}

inline bool is_header_col_other(const std::string& s) {
    std::string lo = s;
    for (char& c : lo) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return lo == "seq_a" || lo == "seq_b" || lo == "seq1" || lo == "seq2" ||
           lo == "query" || lo == "target" || lo == "b" || lo == "fasta_a" ||
           lo == "fasta_b" || lo == "path_a" || lo == "path_b";
}

inline bool parse_tsv_pairs(
    const std::string& path,
    std::vector<InputPair>& pairs,
    std::string& err) {
    pairs.clear();
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        err = "cannot open TSV file: " + path;
        return false;
    }

    std::string line;
    size_t line_no = 0;
    bool saw_data_or_header = false;
    while (std::getline(in, line)) {
        ++line_no;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line[0] == '#') continue;

        std::vector<std::string> cols;
        size_t start = 0;
        while (true) {
            size_t tab = line.find('\t', start);
            if (tab == std::string::npos) {
                cols.push_back(line.substr(start));
                break;
            }
            cols.push_back(line.substr(start, tab - start));
            start = tab + 1;
        }

        if (cols.size() != 2 && cols.size() != 3) {
            std::ostringstream oss;
            oss << path << ":" << line_no
                << ": expected 2 columns (seq_a<TAB>seq_b) or 3 columns (pair_id<TAB>seq_a<TAB>seq_b), got "
                << cols.size();
            err = oss.str();
            return false;
        }

        if (!saw_data_or_header) {
            saw_data_or_header = true;
            if (is_header_col0(cols[0]) &&
                (cols.size() == 2 ? is_header_col_other(cols[1])
                                  : (is_header_col_other(cols[1]) && is_header_col_other(cols[2])))) {
                continue;
            }
        }

        std::string id = (cols.size() == 3) ? cols[0] : ("pair_" + std::to_string(pairs.size() + 1));
        const std::string& raw_a = (cols.size() == 3) ? cols[1] : cols[0];
        const std::string& raw_b = (cols.size() == 3) ? cols[2] : cols[1];

        InputPair p;
        p.id = id;
        std::string e_a, e_b;
        bool ok_a = normalize_and_validate_seq(raw_a, p.a, path + ":" + std::to_string(line_no) + " col A", e_a);
        bool ok_b = normalize_and_validate_seq(raw_b, p.b, path + ":" + std::to_string(line_no) + " col B", e_b);
        if (!ok_a || !ok_b) {
            if (is_regular_file(raw_a) && is_regular_file(raw_b)) {
                std::vector<FastaRecord> ra, rb;
                if (!parse_fasta_file(raw_a, ra, err)) return false;
                if (!parse_fasta_file(raw_b, rb, err)) return false;
                if (ra.size() != 1 || rb.size() != 1) {
                    std::ostringstream oss;
                    oss << path << ":" << line_no
                        << ": FASTA files referenced in TSV must contain exactly 1 record each";
                    err = oss.str();
                    return false;
                }
                p.a = std::move(ra[0].seq);
                p.b = std::move(rb[0].seq);
            } else {
                err = !ok_a ? e_a : e_b;
                return false;
            }
        }
        pairs.push_back(std::move(p));
    }

    if (pairs.empty()) {
        err = path + ": no sequence pairs found";
        return false;
    }
    return true;
}

inline std::string rle_cigar(const std::string& ops) {
    std::string out;
    out.reserve(ops.size() / 2 + 16);
    for (size_t i = 0, j = 0; i < ops.size(); i = j) {
        j = i + 1;
        while (j < ops.size() && ops[j] == ops[i]) ++j;
        out += std::to_string(j - i);
        out.push_back(ops[i]);
    }
    return out;
}

inline bool verify_cigar_ops(
    const std::string& a,
    const std::string& b,
    bool dual,
    int claimed_score,
    const std::string& ops,
    std::string& err) {
    size_t i = 0, j = 0;
    long long score = 0;
    for (size_t k = 0, k2 = 0; k < ops.size(); k = k2) {
        char op = ops[k];
        k2 = k + 1;
        while (k2 < ops.size() && ops[k2] == op) ++k2;
        size_t len = k2 - k;
        if (op == '=') {
            if (i + len > a.size() || j + len > b.size()) {
                err = "CIGAR '=' exceeds sequence bounds";
                return false;
            }
            if (std::memcmp(a.data() + i, b.data() + j, len) != 0) {
                err = "CIGAR '=' covers mismatched bases";
                return false;
            }
            i += len;
            j += len;
        } else if (op == 'X') {
            if (i + len > a.size() || j + len > b.size()) {
                err = "CIGAR 'X' exceeds sequence bounds";
                return false;
            }
            for (size_t t = 0; t < len; ++t) {
                if (a[i + t] == b[j + t]) {
                    err = "CIGAR 'X' covers matching bases";
                    return false;
                }
            }
            score += 4LL * static_cast<long long>(len);
            i += len;
            j += len;
        } else if (op == 'D') {
            if (i + len > a.size()) {
                err = "CIGAR 'D' exceeds query bounds";
                return false;
            }
            long long g = dual ? std::min(6LL + 2LL * static_cast<long long>(len),
                                          24LL + static_cast<long long>(len))
                               : (6LL + 2LL * static_cast<long long>(len));
            score += g;
            i += len;
        } else if (op == 'I') {
            if (j + len > b.size()) {
                err = "CIGAR 'I' exceeds target bounds";
                return false;
            }
            long long g = dual ? std::min(6LL + 2LL * static_cast<long long>(len),
                                          24LL + static_cast<long long>(len))
                               : (6LL + 2LL * static_cast<long long>(len));
            score += g;
            j += len;
        } else {
            err = std::string("unexpected CIGAR op '") + op + "'";
            return false;
        }
    }
    if (i != a.size() || j != b.size()) {
        err = "CIGAR does not span full global alignment";
        return false;
    }
    if (score != static_cast<long long>(claimed_score)) {
        std::ostringstream oss;
        oss << "CIGAR replay score " << score << " != claimed score " << claimed_score;
        err = oss.str();
        return false;
    }
    return true;
}

inline std::string json_escape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (unsigned char c : s) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", static_cast<unsigned>(c));
                    out += buf;
                } else {
                    out.push_back(static_cast<char>(c));
                }
        }
    }
    return out;
}

inline std::string csv_escape(const std::string& s) {
    bool need_quote = false;
    for (char c : s) {
        if (c == ',' || c == '"' || c == '\n' || c == '\r') {
            need_quote = true;
            break;
        }
    }
    if (!need_quote) return s;
    std::string out = "\"";
    for (char c : s) {
        if (c == '"') out += "\"\"";
        else out.push_back(c);
    }
    out.push_back('"');
    return out;
}

}  // namespace wp
