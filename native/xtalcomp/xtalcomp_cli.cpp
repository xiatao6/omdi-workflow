/**********************************************************************
 * xtalcomp_cli — JSON stdin/stdout wrapper around XtalComp::compare
 *
 * Input JSON schema (single object):
 * {
 *   "cart_tol": 0.05,
 *   "angle_tol": 0.25,
 *   "reduce_to_primitive": true,
 *   "structure1": {
 *     "cell": [[a1,a2,a3],[b1,b2,b3],[c1,c2,c3]],
 *     "types": [1, 8, ...],
 *     "frac_coords": [[x,y,z], ...]
 *   },
 *   "structure2": { ... }
 * }
 *
 * Output JSON:
 * {"match": true/false, "transform": [16 floats row-major 4x4] or null}
 **********************************************************************/

#include "xtalcomp.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string read_all(std::istream &in) {
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

void skip_ws(const std::string &s, size_t &i) {
    while (i < s.size() && (s[i] == ' ' || s[i] == '\t' || s[i] == '\n' || s[i] == '\r')) {
        ++i;
    }
}

bool expect_char(const std::string &s, size_t &i, char ch) {
    skip_ws(s, i);
    if (i >= s.size() || s[i] != ch) {
        return false;
    }
    ++i;
    return true;
}

bool parse_number(const std::string &s, size_t &i, double &out) {
    skip_ws(s, i);
    if (i >= s.size()) {
        return false;
    }
    char *end = nullptr;
    out = std::strtod(s.c_str() + i, &end);
    if (end == s.c_str() + i) {
        return false;
    }
    i = static_cast<size_t>(end - s.c_str());
    return true;
}

bool parse_bool(const std::string &s, size_t &i, bool &out) {
    skip_ws(s, i);
    if (s.compare(i, 4, "true") == 0) {
        out = true;
        i += 4;
        return true;
    }
    if (s.compare(i, 5, "false") == 0) {
        out = false;
        i += 5;
        return true;
    }
    return false;
}

// On a non-matching key the read position is restored, so the caller can try the next key.
// (The original wrapper consumed the opening quote on failure, which made every key after
// the first one unparseable.)
bool parse_string_key_impl(const std::string &s, size_t &i, const char *key);

bool parse_string_key(const std::string &s, size_t &i, const char *key) {
    const size_t start = i;
    if (parse_string_key_impl(s, i, key)) {
        return true;
    }
    i = start;
    return false;
}

bool parse_string_key_impl(const std::string &s, size_t &i, const char *key) {
    skip_ws(s, i);
    if (!expect_char(s, i, '"')) {
        return false;
    }
    const size_t key_len = std::strlen(key);
    if (s.compare(i, key_len, key) != 0) {
        return false;
    }
    i += key_len;
    if (!expect_char(s, i, '"')) {
        return false;
    }
    skip_ws(s, i);
    if (!expect_char(s, i, ':')) {
        return false;
    }
    return true;
}

bool parse_double_array(const std::string &s, size_t &i, std::vector<double> &out) {
    if (!expect_char(s, i, '[')) {
        return false;
    }
    out.clear();
    skip_ws(s, i);
    if (i < s.size() && s[i] == ']') {
        ++i;
        return true;
    }
    while (true) {
        double v = 0.0;
        if (!parse_number(s, i, v)) {
            return false;
        }
        out.push_back(v);
        skip_ws(s, i);
        if (i < s.size() && s[i] == ',') {
            ++i;
            continue;
        }
        if (i < s.size() && s[i] == ']') {
            ++i;
            return true;
        }
        return false;
    }
}

bool parse_int_array(const std::string &s, size_t &i, std::vector<unsigned int> &out) {
    std::vector<double> tmp;
    if (!parse_double_array(s, i, tmp)) {
        return false;
    }
    out.clear();
    out.reserve(tmp.size());
    for (double v : tmp) {
        if (v < 0.0) {
            return false;
        }
        out.push_back(static_cast<unsigned int>(v + 0.5));
    }
    return true;
}

bool parse_matrix3(const std::string &s, size_t &i, XcMatrix &mat) {
    if (!expect_char(s, i, '[')) {
        return false;
    }
    for (int r = 0; r < 3; ++r) {
        std::vector<double> row;
        if (!parse_double_array(s, i, row) || row.size() != 3) {
            return false;
        }
        mat[r][0] = row[0];
        mat[r][1] = row[1];
        mat[r][2] = row[2];
        skip_ws(s, i);
        if (r < 2) {
            if (!expect_char(s, i, ',')) {
                return false;
            }
        }
    }
    if (!expect_char(s, i, ']')) {
        return false;
    }
    return true;
}

bool parse_frac_coords(const std::string &s, size_t &i, std::vector<XcVector> &out) {
    if (!expect_char(s, i, '[')) {
        return false;
    }
    out.clear();
    skip_ws(s, i);
    if (i < s.size() && s[i] == ']') {
        ++i;
        return true;
    }
    while (true) {
        std::vector<double> xyz;
        if (!parse_double_array(s, i, xyz) || xyz.size() != 3) {
            return false;
        }
        out.push_back(XcVector(xyz[0], xyz[1], xyz[2]));
        skip_ws(s, i);
        if (i < s.size() && s[i] == ',') {
            ++i;
            continue;
        }
        if (i < s.size() && s[i] == ']') {
            ++i;
            return true;
        }
        return false;
    }
}

struct StructurePayload {
    XcMatrix cell;
    std::vector<unsigned int> types;
    std::vector<XcVector> frac;
};

bool parse_structure_object(const std::string &s, size_t &i, StructurePayload &st) {
    if (!expect_char(s, i, '{')) {
        return false;
    }
    bool have_cell = false;
    bool have_types = false;
    bool have_frac = false;
    while (true) {
        skip_ws(s, i);
        if (i < s.size() && s[i] == '}') {
            ++i;
            break;
        }
        if (parse_string_key(s, i, "cell")) {
            if (!parse_matrix3(s, i, st.cell)) {
                return false;
            }
            have_cell = true;
        } else if (parse_string_key(s, i, "types")) {
            if (!parse_int_array(s, i, st.types)) {
                return false;
            }
            have_types = true;
        } else if (parse_string_key(s, i, "frac_coords")) {
            if (!parse_frac_coords(s, i, st.frac)) {
                return false;
            }
            have_frac = true;
        } else {
            return false;
        }
        skip_ws(s, i);
        if (i < s.size() && s[i] == ',') {
            ++i;
            continue;
        }
    }
    return have_cell && have_types && have_frac
        && st.types.size() == st.frac.size()
        && !st.types.empty();
}

bool parse_request(const std::string &json, double &cart_tol, double &angle_tol,
                   bool &reduce, StructurePayload &s1, StructurePayload &s2) {
    size_t i = 0;
    cart_tol = 0.05;
    angle_tol = 0.25;
    reduce = true;

    if (!expect_char(json, i, '{')) {
        return false;
    }
    bool have_s1 = false;
    bool have_s2 = false;
    while (true) {
        skip_ws(json, i);
        if (i < json.size() && json[i] == '}') {
            ++i;
            break;
        }
        if (parse_string_key(json, i, "cart_tol")) {
            if (!parse_number(json, i, cart_tol)) {
                return false;
            }
        } else if (parse_string_key(json, i, "angle_tol")) {
            if (!parse_number(json, i, angle_tol)) {
                return false;
            }
        } else if (parse_string_key(json, i, "reduce_to_primitive")) {
            if (!parse_bool(json, i, reduce)) {
                return false;
            }
        } else if (parse_string_key(json, i, "structure1")) {
            if (!parse_structure_object(json, i, s1)) {
                return false;
            }
            have_s1 = true;
        } else if (parse_string_key(json, i, "structure2")) {
            if (!parse_structure_object(json, i, s2)) {
                return false;
            }
            have_s2 = true;
        } else {
            return false;
        }
        skip_ws(json, i);
        if (i < json.size() && json[i] == ',') {
            ++i;
            continue;
        }
    }
    return have_s1 && have_s2;
}

void print_transform_json(const float transform[16]) {
    std::printf("[");
    for (int k = 0; k < 16; ++k) {
        if (k > 0) {
            std::printf(",");
        }
        std::printf("%.9g", static_cast<double>(transform[k]));
    }
    std::printf("]");
}

}  // namespace

int main(int argc, char **argv) {
    std::string json;
    if (argc >= 2) {
        std::ifstream fin(argv[1], std::ios::binary);
        if (!fin) {
            std::fprintf(stderr, "ERROR: cannot open input file: %s\n", argv[1]);
            return 2;
        }
        json = read_all(fin);
    } else {
        json = read_all(std::cin);
    }

    double cart_tol = 0.05;
    double angle_tol = 0.25;
    bool reduce = true;
    StructurePayload s1;
    StructurePayload s2;
    if (!parse_request(json, cart_tol, angle_tol, reduce, s1, s2)) {
        std::fprintf(stderr, "ERROR: invalid JSON payload\n");
        return 2;
    }

    float transform[16] = {0};
    const bool match = XtalComp::compare(
        s1.cell, s1.types, s1.frac,
        s2.cell, s2.types, s2.frac,
        transform, cart_tol, angle_tol, reduce);

    std::printf("{\"match\": %s, \"transform\": ", match ? "true" : "false");
    if (match) {
        print_transform_json(transform);
    } else {
        std::printf("null");
    }
    std::printf("}\n");
    return 0;
}
