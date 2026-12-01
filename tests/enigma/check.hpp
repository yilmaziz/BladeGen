// Minimal test helpers: no external dependency, so the project builds offline.
#pragma once

#include <cmath>
#include <cstdio>

// MSVC runtime: a failed CRT assertion or checked-iterator error (e.g. a vector index out of range
// in a Debug build), an invalid-parameter error or abort() opens a modal window that waits for a
// click, so an unattended test run hangs (ENG-069, ENG-125). Every test executable includes this
// header, so its static initialiser sends those reports to stderr and ends the process with exit
// code 3 instead: the test fails, with the message in its log, and nothing waits for a person.
// Nothing is suppressed; a CRT report still fails the test. tests/crt_report_selftest.cpp checks it.
#if defined(_MSC_VER)
#include <crtdbg.h>

#include <cstdint>
#include <cstdlib>

namespace enigma::test::detail {

// Exit code of a test ended by a CRT report; cmake/crt_report_check.cmake requires exactly this value.
inline constexpr int crt_exit_code = 3;

inline void crt_invalid_parameter(const wchar_t*, const wchar_t*, const wchar_t*, unsigned, std::uintptr_t) {
    std::fflush(stdout);  // CHECK lines printed so far stay before the report in the log
    std::fputs("CRT: invalid parameter\n", stderr);
    std::fflush(stderr);
    std::_Exit(crt_exit_code);
}

inline int crt_report(int type, char* message, int* result) {
    if (type == _CRT_WARN) return 0;  // plain debug output: default handling, no window
    std::fflush(stdout);
    std::fputs(message != nullptr ? message : "CRT: report\n", stderr);
    std::fflush(stderr);
    if (result != nullptr) *result = 0;
    std::_Exit(crt_exit_code);
}

struct NoModalCrt {
    NoModalCrt() {
        // Debug builds only (no-ops otherwise). Even if the hook were lost, assertions and errors would
        // go to stderr, not to a window.
        _CrtSetReportMode(_CRT_ASSERT, _CRTDBG_MODE_FILE);
        _CrtSetReportFile(_CRT_ASSERT, _CRTDBG_FILE_STDERR);
        _CrtSetReportMode(_CRT_ERROR, _CRTDBG_MODE_FILE);
        _CrtSetReportFile(_CRT_ERROR, _CRTDBG_FILE_STDERR);
        _CrtSetReportHook2(_CRT_RPTHOOK_INSTALL, crt_report);
        _set_invalid_parameter_handler(crt_invalid_parameter);
        // Abort message on, Windows Error Reporting off, set outright so an earlier setting (such as the
        // header tools/guard_probe.sh force-includes) cannot leave the message off (ENG-125 F2, F5). The
        // Debug message arrives as a _CRT_ERROR report, which crt_report prints.
        _set_abort_behavior(_WRITE_ABORT_MSG, _WRITE_ABORT_MSG | _CALL_REPORTFAULT);
    }
};
inline NoModalCrt no_modal_crt;

}  // namespace enigma::test::detail
#endif

namespace enigma::test {

inline int& failures() {
    static int count = 0;
    return count;
}

inline void report(bool ok, const char* expr, const char* file, int line) {
    if (ok) return;
    ++failures();
    std::printf("FAIL %s:%d  %s\n", file, line, expr);
}

inline void report_near(double a, double b, double tol, const char* expr, const char* file, int line) {
    if (std::abs(a - b) <= tol) return;
    ++failures();
    std::printf("FAIL %s:%d  %s  (got %.15g, expected %.15g, tol %.3g)\n", file, line, expr, a, b, tol);
}

}  // namespace enigma::test

#define CHECK(expr) ::enigma::test::report((expr), #expr, __FILE__, __LINE__)
#define CHECK_NEAR(a, b, tol) ::enigma::test::report_near((a), (b), (tol), #a " ~ " #b, __FILE__, __LINE__)
#define CHECK_THROWS(expr)                                                        \
    do {                                                                          \
        bool threw = false;                                                       \
        try { (void)(expr); } catch (...) { threw = true; }                       \
        ::enigma::test::report(threw, "throws: " #expr, __FILE__, __LINE__);      \
    } while (0)
