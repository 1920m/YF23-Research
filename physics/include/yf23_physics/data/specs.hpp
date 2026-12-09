#pragma once
// Reader for data/yf23/yf23_specs.json (Gate 0 step 0.2).
// Each numeric entry is {"value": ..., "class": "A".."D", "provenance": ...}. The unit comes from the
// key suffix and is converted to SI exactly (docs/CONVENTIONS.md section 1).
#include <filesystem>
#include <initializer_list>
#include <memory>
#include <string>
#include <string_view>

namespace yf23::data {

struct SpecValue {
    double si;               // value converted to SI (m, m^2, rad, kg, N, ...)
    char cls;                // confidence class 'A' (primary) .. 'D' (assumed)
    std::string provenance;  // published / derived / inferred / assumed
};

class Specs {
public:
    static Specs from_file(const std::filesystem::path& path);
    static Specs from_string(std::string_view json_text);
    ~Specs();
    Specs(Specs&&) noexcept;
    Specs& operator=(Specs&&) noexcept;

    // path like "dimensions/span_m". Throws std::runtime_error if the entry is missing,
    // not numeric, lacks a valid class, or its key has no known unit suffix.
    SpecValue number(std::string_view path) const;

private:
    struct Impl;
    explicit Specs(std::unique_ptr<Impl> impl);
    std::unique_ptr<Impl> impl_;
};

// Weakest (least certain) class among inputs: a derived value inherits it. 'D' is weakest.
char weakest(std::initializer_list<char> classes);

}  // namespace yf23::data
