#pragma once
// The "meta" block every result file carries (docs/CONVENTIONS.md section 6).
#include <nlohmann/json.hpp>

#include <chrono>
#include <cstdio>
#include <format>
#include <string>

namespace yf23::validation {

inline std::string run_command(const char* cmd) {
#if defined(_WIN32)
    FILE* p = _popen(cmd, "r");
#else
    FILE* p = popen(cmd, "r");
#endif
    if (!p) return {};
    std::string out;
    char buf[256];
    while (std::fgets(buf, sizeof buf, p)) out += buf;
#if defined(_WIN32)
    _pclose(p);
#else
    pclose(p);
#endif
    while (!out.empty() && (out.back() == '\n' || out.back() == '\r')) out.pop_back();
    return out;
}

inline nlohmann::json run_meta(const std::string& method) {
    nlohmann::json m;
    m["git_commit"] = run_command("git rev-parse HEAD");
    m["git_dirty"] = !run_command("git status --porcelain --untracked-files=no").empty();
#if defined(_MSC_VER)
    m["compiler"] = "MSVC";
    m["compiler_version"] = std::to_string(_MSC_FULL_VER);
#elif defined(__clang__)
    m["compiler"] = "clang";
    m["compiler_version"] = __clang_version__;
#elif defined(__GNUC__)
    m["compiler"] = "gcc";
    m["compiler_version"] = __VERSION__;
#endif
#if defined(_WIN32)
    m["os"] = "Windows";
#elif defined(__linux__)
    m["os"] = "Linux";
#else
    m["os"] = "other";
#endif
    m["method"] = method;
    m["units"] = "SI";
    m["created_utc"] = std::format("{:%FT%TZ}", std::chrono::floor<std::chrono::seconds>(std::chrono::system_clock::now()));
    return m;
}

}  // namespace yf23::validation
