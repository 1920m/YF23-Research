#include <yf23_physics/data/specs.hpp>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <fstream>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace yf23::data {

struct Specs::Impl {
    nlohmann::json j;
};

Specs::Specs(std::unique_ptr<Impl> impl) : impl_(std::move(impl)) {}
Specs::~Specs() = default;
Specs::Specs(Specs&&) noexcept = default;
Specs& Specs::operator=(Specs&&) noexcept = default;

Specs Specs::from_file(const std::filesystem::path& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Specs: cannot open " + path.string());
    auto impl = std::make_unique<Impl>();
    impl->j = nlohmann::json::parse(in);
    return Specs(std::move(impl));
}

Specs Specs::from_string(std::string_view text) {
    auto impl = std::make_unique<Impl>();
    impl->j = nlohmann::json::parse(text);
    return Specs(std::move(impl));
}

namespace {
// Exact conversion factors to SI (docs/CONVENTIONS.md). Longest suffixes first.
constexpr double kFt = 0.3048;
const std::array<std::pair<std::string_view, double>, 9> kSuffixes{{
    {"_ft2", kFt * kFt}, {"_m2", 1.0}, {"_deg", std::numbers::pi / 180.0}, {"_lbf", 4.4482216152605},
    {"_lb", 0.45359237}, {"_nmi", 1852.0}, {"_ft", kFt}, {"_kg", 1.0}, {"_m", 1.0},
}};

double si_factor(std::string_view key) {
    if (key.ends_with("_each")) key.remove_suffix(5);
    for (const auto& [suffix, factor] : kSuffixes)
        if (key.ends_with(suffix)) return factor;
    throw std::runtime_error("Specs: no known unit suffix in key '" + std::string(key) + "'");
}
}  // namespace

SpecValue Specs::number(std::string_view path) const {
    const nlohmann::json* node = &impl_->j;
    std::string key;
    std::size_t start = 0;
    while (start <= path.size()) {
        const auto end = std::min(path.find('/', start), path.size());
        key = std::string(path.substr(start, end - start));
        if (!node->is_object() || !node->contains(key))
            throw std::runtime_error("Specs: missing entry '" + std::string(path) + "'");
        node = &(*node)[key];
        start = end + 1;
    }
    if (!node->is_object() || !node->contains("value") || !(*node)["value"].is_number())
        throw std::runtime_error("Specs: '" + std::string(path) + "' has no numeric value");
    const auto cls_it = node->find("class");
    if (cls_it == node->end() || !cls_it->is_string() || cls_it->get<std::string>().size() != 1 ||
        std::string_view("ABCD").find(cls_it->get<std::string>()[0]) == std::string_view::npos)
        throw std::runtime_error("Specs: '" + std::string(path) + "' needs a class A, B, C or D");
    return {(*node)["value"].get<double>() * si_factor(key), cls_it->get<std::string>()[0],
            node->value("provenance", std::string{})};
}

char weakest(std::initializer_list<char> classes) {
    char w = 'A';
    for (char c : classes) w = std::max(w, c);  // 'A' < 'B' < 'C' < 'D'
    return w;
}

}  // namespace yf23::data
