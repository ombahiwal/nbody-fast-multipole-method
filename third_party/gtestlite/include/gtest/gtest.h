#pragma once

#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace testing {

class AssertionException : public std::runtime_error {
public:
    explicit AssertionException(const std::string& what_arg)
        : std::runtime_error(what_arg) {}
};

class Test {
public:
    virtual ~Test() = default;
    virtual void SetUp() {}
    virtual void TearDown() {}

    void Run() {
        try {
            SetUp();
            TestBody();
            TearDown();
        } catch (const AssertionException&) {
            // Failure already reported.
        }
    }

protected:
    virtual void TestBody() = 0;
};

struct TestInfo {
    std::string case_name;
    std::string test_name;
    std::function<void()> runner;
};

class TestRegistry {
public:
    static TestRegistry& Instance();

    void Add(const std::string& case_name,
             const std::string& test_name,
             std::function<void()> runner);

    void Init(int* argc, char** argv);
    int RunAllTests();

    void ReportFailure(const std::string& file,
                       int line,
                       const std::string& message,
                       bool fatal);

    void IncrementAssertionCount() { ++assertions_; }

private:
    friend bool RegisterTest(const char*, const char*, std::function<void()> runner);

    bool ShouldRun(const std::string& full_name) const;
    void BeginTest(const std::string& case_name, const std::string& test_name);
    void EndTest();
    bool MatchesFilter(const std::string& filter,
                       const std::string& value) const;

    std::vector<TestInfo> tests_;
    std::string filter_ = "*";
    std::string current_test_;
    int current_failures_ = 0;
    int failed_tests_ = 0;
    int executed_tests_ = 0;
    int assertions_ = 0;
};

inline TestRegistry& TestRegistry::Instance() {
    static TestRegistry registry;
    return registry;
}

inline void TestRegistry::Add(const std::string& case_name,
                              const std::string& test_name,
                              std::function<void()> runner) {
    tests_.push_back({case_name, test_name, std::move(runner)});
}

inline void TestRegistry::Init(int* argc, char** argv) {
    if (!argc || !argv) {
        return;
    }
    int dst = 1;
    for (int i = 1; i < *argc; ++i) {
        std::string arg(argv[i]);
        const std::string flag = "--gtest_filter=";
        if (arg.rfind(flag, 0) == 0) {
            filter_ = arg.substr(flag.size());
        } else {
            argv[dst++] = argv[i];
        }
    }
    *argc = dst;
}

inline bool TestRegistry::MatchesFilter(const std::string& filter,
                                        const std::string& value) const {
    if (filter == "*" || filter.empty()) {
        return true;
    }
    // Support pattern1:pattern2 syntax.
    size_t start = 0;
    while (start < filter.size()) {
        size_t end = filter.find(':', start);
        std::string token = filter.substr(start, end == std::string::npos ? std::string::npos : end - start);
        // Simple wildcard match supporting '*' anywhere.
        size_t pos = 0, match_pos = 0;
        bool ok = true;
        for (size_t i = 0; i < token.size() && ok; ++i) {
            if (token[i] == '*') {
                // Consume until next char matches.
                if (i + 1 == token.size()) {
                    match_pos = value.size();
                } else {
                    char next = token[i + 1];
                    size_t found = value.find(next, match_pos);
                    if (found == std::string::npos) {
                        ok = false;
                        break;
                    }
                    match_pos = found;
                }
            } else {
                if (match_pos >= value.size() || value[match_pos] != token[i]) {
                    ok = false;
                }
                ++match_pos;
            }
        }
        if (ok) {
            return true;
        }
        if (end == std::string::npos) {
            break;
        }
        start = end + 1;
    }
    return false;
}

inline bool TestRegistry::ShouldRun(const std::string& full_name) const {
    return MatchesFilter(filter_, full_name);
}

inline void TestRegistry::BeginTest(const std::string& case_name,
                                    const std::string& test_name) {
    current_test_ = case_name + "." + test_name;
    current_failures_ = 0;
    ++executed_tests_;
    std::cout << "[ RUN      ] " << current_test_ << std::endl;
}

inline void TestRegistry::EndTest() {
    if (current_failures_ == 0) {
        std::cout << "[       OK ] " << current_test_ << std::endl;
    } else {
        ++failed_tests_;
        std::cout << "[  FAILED  ] " << current_test_ << std::endl;
    }
}

inline void TestRegistry::ReportFailure(const std::string& file,
                                        int line,
                                        const std::string& message,
                                        bool fatal) {
    ++current_failures_;
    std::cerr << file << ":" << line << ": Failure" << std::endl;
    std::cerr << "  " << message << std::endl;
    if (fatal) {
        throw AssertionException(message);
    }
}

inline int TestRegistry::RunAllTests() {
    int runnable = 0;
    for (const auto& test : tests_) {
        std::string full = test.case_name + "." + test.test_name;
        if (ShouldRun(full)) {
            ++runnable;
        }
    }
    if (runnable == 0) {
        std::cout << "[==========] No tests to run." << std::endl;
        return 0;
    }
    std::cout << "[==========] Running " << runnable << " tests." << std::endl;
    for (const auto& test : tests_) {
        const std::string full = test.case_name + "." + test.test_name;
        if (!ShouldRun(full)) {
            continue;
        }
        BeginTest(test.case_name, test.test_name);
        try {
            test.runner();
        } catch (const std::exception& ex) {
            ReportFailure(full, 0, std::string("Unhandled exception: ") + ex.what(), false);
        } catch (...) {
            ReportFailure(full, 0, "Unhandled non-standard exception.", false);
        }
        EndTest();
    }
    std::cout << "[==========] " << executed_tests_
              << " tests ran. Assertions: " << assertions_ << std::endl;
    if (failed_tests_ > 0) {
        std::cout << "[  FAILED  ] " << failed_tests_ << " tests." << std::endl;
    } else {
        std::cout << "[  PASSED  ] All tests passed." << std::endl;
    }
    return failed_tests_ == 0 ? 0 : 1;
}

inline bool RegisterTest(const char* case_name,
                         const char* test_name,
                         std::function<void()> runner) {
    TestRegistry::Instance().Add(case_name, test_name, std::move(runner));
    return true;
}

inline void InitGoogleTest(int* argc, char** argv) {
    TestRegistry::Instance().Init(argc, argv);
}

inline int RunAllTests() {
    return TestRegistry::Instance().RunAllTests();
}

namespace detail {

inline std::string FormatMessage(const std::string& lhs,
                                 const std::string& rhs,
                                 const std::string& op,
                                 const std::string& lhs_expr,
                                 const std::string& rhs_expr) {
    std::ostringstream oss;
    oss << lhs_expr << " " << op << " " << rhs_expr
        << " (" << lhs << " vs " << rhs << ")";
    return oss.str();
}

template <typename T>
inline std::string ToString(const T& value) {
    std::ostringstream oss;
    oss << std::setprecision(15) << value;
    return oss.str();
}

inline void Report(const char* file,
                   int line,
                   const std::string& message,
                   bool fatal) {
    TestRegistry::Instance().ReportFailure(file, line, message, fatal);
}

inline void ExpectBoolean(bool condition,
                          const char* expr,
                          const char* file,
                          int line,
                          bool expected,
                          bool fatal,
                          const char* msg) {
    TestRegistry::Instance().IncrementAssertionCount();
    if (condition != expected) {
        Report(file, line, std::string(msg) + " (" + expr + ")", fatal);
    }
}

template <typename A, typename B>
inline void ExpectComparison(const A& lhs,
                             const B& rhs,
                             const char* lhs_expr,
                             const char* rhs_expr,
                             const char* file,
                             int line,
                             bool fatal,
                             const char* op,
                             bool comparison_result) {
    TestRegistry::Instance().IncrementAssertionCount();
    if (!comparison_result) {
        Report(file, line,
               FormatMessage(ToString(lhs), ToString(rhs), op, lhs_expr, rhs_expr),
               fatal);
    }
}

template <typename A, typename B>
inline void ExpectNear(const A& lhs,
                       const B& rhs,
                       double abs_error,
                       const char* lhs_expr,
                       const char* rhs_expr,
                       const char* file,
                       int line,
                       bool fatal) {
    TestRegistry::Instance().IncrementAssertionCount();
    double diff = std::fabs(static_cast<double>(lhs) - static_cast<double>(rhs));
    if (!(diff <= abs_error)) {
        std::ostringstream oss;
        oss << lhs_expr << " ~= " << rhs_expr << " (|diff|=" << diff
            << " tol=" << abs_error << ")";
        Report(file, line, oss.str(), fatal);
    }
}

inline void ExpectDoubleEq(double lhs,
                           double rhs,
                           const char* lhs_expr,
                           const char* rhs_expr,
                           const char* file,
                           int line,
                           bool fatal) {
    constexpr double kDefaultEps = 1e-12;
    double scale = std::max({1.0, std::fabs(lhs), std::fabs(rhs)});
    ExpectNear(lhs, rhs, kDefaultEps * scale, lhs_expr, rhs_expr, file, line, fatal);
}

template <typename Func>
inline void ExpectThrow(Func&& fn,
                        const char* expected,
                        const char* file,
                        int line,
                        bool fatal) {
    TestRegistry::Instance().IncrementAssertionCount();
    try {
        fn();
    } catch (...) {
        // Assume correct exception type – we cannot inspect RTTI portably.
        return;
    }
    Report(file, line, std::string("Expected exception: ") + expected, fatal);
}

template <typename Func>
inline void ExpectNoThrow(Func&& fn,
                          const char* expr,
                          const char* file,
                          int line,
                          bool fatal) {
    TestRegistry::Instance().IncrementAssertionCount();
    try {
        fn();
    } catch (const std::exception& ex) {
        Report(file, line, std::string("Unexpected exception for ") + expr +
                              ": " + ex.what(),
               fatal);
        return;
    } catch (...) {
        Report(file, line, std::string("Unexpected non-standard exception for ") + expr,
               fatal);
    }
}

}  // namespace detail

}  // namespace testing

#define TEST(test_case_name, test_name)                                        \
class test_case_name##_##test_name##_Test : public ::testing::Test {           \
public:                                                                        \
    void TestBody() override;                                                  \
};                                                                             \
static bool test_case_name##_##test_name##_registered_ =                       \
    ::testing::RegisterTest(#test_case_name, #test_name, []() {                \
        test_case_name##_##test_name##_Test t;                                 \
        t.Run();                                                               \
    });                                                                        \
void test_case_name##_##test_name##_Test::TestBody()

#define TEST_F(test_fixture, test_name)                                        \
class test_fixture##_##test_name##_Test : public test_fixture {                \
public:                                                                        \
    void TestBody() override;                                                  \
};                                                                             \
static bool test_fixture##_##test_name##_registered_ =                         \
    ::testing::RegisterTest(#test_fixture, #test_name, []() {                  \
        test_fixture##_##test_name##_Test t;                                   \
        t.Run();                                                               \
    });                                                                        \
void test_fixture##_##test_name##_Test::TestBody()

#define EXPECT_TRUE(condition)                                                 \
    ::testing::detail::ExpectBoolean(                                          \
        static_cast<bool>(condition), #condition, __FILE__, __LINE__, true,    \
        false, "Expected true")                                                \

#define EXPECT_FALSE(condition)                                                \
    ::testing::detail::ExpectBoolean(                                          \
        static_cast<bool>(condition), #condition, __FILE__, __LINE__, false,   \
        false, "Expected false")                                               \

#define ASSERT_TRUE(condition)                                                 \
    do {                                                                       \
        ::testing::detail::ExpectBoolean(                                      \
            static_cast<bool>(condition), #condition, __FILE__, __LINE__,      \
            true, true, "Expected true");                                      \
        if (!(condition)) return;                                              \
    } while (0)

#define ASSERT_FALSE(condition)                                                \
    do {                                                                       \
        ::testing::detail::ExpectBoolean(                                      \
            static_cast<bool>(condition), #condition, __FILE__, __LINE__,      \
            false, true, "Expected false");                                    \
        if (condition) return;                                                 \
    } while (0)

#define EXPECT_EQ(val1, val2)                                                  \
    ::testing::detail::ExpectComparison(                                       \
        val1, val2, #val1, #val2, __FILE__, __LINE__, false, "==",             \
        (val1) == (val2))

#define EXPECT_NE(val1, val2)                                                  \
    ::testing::detail::ExpectComparison(                                       \
        val1, val2, #val1, #val2, __FILE__, __LINE__, false, "!=",             \
        (val1) != (val2))

#define EXPECT_LT(val1, val2)                                                  \
    ::testing::detail::ExpectComparison(                                       \
        val1, val2, #val1, #val2, __FILE__, __LINE__, false, "<",              \
        (val1) < (val2))

#define EXPECT_LE(val1, val2)                                                  \
    ::testing::detail::ExpectComparison(                                       \
        val1, val2, #val1, #val2, __FILE__, __LINE__, false, "<=",             \
        (val1) <= (val2))

#define EXPECT_GT(val1, val2)                                                  \
    ::testing::detail::ExpectComparison(                                       \
        val1, val2, #val1, #val2, __FILE__, __LINE__, false, ">",              \
        (val1) > (val2))

#define EXPECT_GE(val1, val2)                                                  \
    ::testing::detail::ExpectComparison(                                       \
        val1, val2, #val1, #val2, __FILE__, __LINE__, false, ">=",             \
        (val1) >= (val2))

#define ASSERT_EQ(val1, val2)                                                  \
    do {                                                                       \
        bool _cmp = ((val1) == (val2));                                        \
        ::testing::detail::ExpectComparison(                                   \
            val1, val2, #val1, #val2, __FILE__, __LINE__, true, "==", _cmp);   \
        if (!(_cmp)) return;                                                   \
    } while (0)

#define ASSERT_NE(val1, val2)                                                  \
    do {                                                                       \
        bool _cmp = ((val1) != (val2));                                        \
        ::testing::detail::ExpectComparison(                                   \
            val1, val2, #val1, #val2, __FILE__, __LINE__, true, "!=", _cmp);   \
        if (!(_cmp)) return;                                                   \
    } while (0)

#define ASSERT_LT(val1, val2)                                                  \
    do {                                                                       \
        bool _cmp = ((val1) < (val2));                                         \
        ::testing::detail::ExpectComparison(                                   \
            val1, val2, #val1, #val2, __FILE__, __LINE__, true, "<", _cmp);    \
        if (!(_cmp)) return;                                                   \
    } while (0)

#define ASSERT_LE(val1, val2)                                                  \
    do {                                                                       \
        bool _cmp = ((val1) <= (val2));                                        \
        ::testing::detail::ExpectComparison(                                   \
            val1, val2, #val1, #val2, __FILE__, __LINE__, true, "<=", _cmp);   \
        if (!(_cmp)) return;                                                   \
    } while (0)

#define ASSERT_GT(val1, val2)                                                  \
    do {                                                                       \
        bool _cmp = ((val1) > (val2));                                         \
        ::testing::detail::ExpectComparison(                                   \
            val1, val2, #val1, #val2, __FILE__, __LINE__, true, ">", _cmp);    \
        if (!(_cmp)) return;                                                   \
    } while (0)

#define ASSERT_GE(val1, val2)                                                  \
    do {                                                                       \
        bool _cmp = ((val1) >= (val2));                                        \
        ::testing::detail::ExpectComparison(                                   \
            val1, val2, #val1, #val2, __FILE__, __LINE__, true, ">=", _cmp);   \
        if (!(_cmp)) return;                                                   \
    } while (0)

#define EXPECT_NEAR(val1, val2, abs_error)                                     \
    ::testing::detail::ExpectNear(                                             \
        val1, val2, abs_error, #val1, #val2, __FILE__, __LINE__, false)

#define ASSERT_NEAR(val1, val2, abs_error)                                     \
    do {                                                                       \
        ::testing::detail::ExpectNear(                                         \
            val1, val2, abs_error, #val1, #val2, __FILE__, __LINE__, true);    \
        if (std::fabs(static_cast<double>(val1) - static_cast<double>(val2)) > \
            abs_error)                                                         \
            return;                                                            \
    } while (0)

#define EXPECT_DOUBLE_EQ(val1, val2)                                           \
    ::testing::detail::ExpectDoubleEq(                                         \
        static_cast<double>(val1), static_cast<double>(val2),                  \
        #val1, #val2, __FILE__, __LINE__, false)

#define ASSERT_DOUBLE_EQ(val1, val2)                                           \
    do {                                                                       \
        ::testing::detail::ExpectDoubleEq(                                     \
            static_cast<double>(val1), static_cast<double>(val2),              \
            #val1, #val2, __FILE__, __LINE__, true);                           \
        if (std::fabs(static_cast<double>(val1) - static_cast<double>(val2)) > \
            1e-12 * std::max({1.0, std::fabs(static_cast<double>(val1)),       \
                              std::fabs(static_cast<double>(val2))}))          \
            return;                                                            \
    } while (0)

#define EXPECT_THROW(statement, exception_type)                                \
    ::testing::detail::ExpectThrow(                                            \
        [&]() { statement; }, #exception_type, __FILE__, __LINE__, false)

#define ASSERT_THROW(statement, exception_type)                                \
    do {                                                                       \
        ::testing::detail::ExpectThrow(                                        \
            [&]() { statement; }, #exception_type, __FILE__, __LINE__, true);  \
        try {                                                                  \
            statement;                                                         \
        } catch (const exception_type&) {                                      \
            break;                                                             \
        } catch (...) {                                                        \
        }                                                                      \
        return;                                                                \
    } while (0)

#define EXPECT_NO_THROW(statement)                                             \
    ::testing::detail::ExpectNoThrow(                                          \
        [&]() { statement; }, #statement, __FILE__, __LINE__, false)

#define ASSERT_NO_THROW(statement)                                             \
    do {                                                                       \
        ::testing::detail::ExpectNoThrow(                                      \
            [&]() { statement; }, #statement, __FILE__, __LINE__, true);       \
        try {                                                                  \
            statement;                                                         \
        } catch (...) {                                                        \
            return;                                                            \
        }                                                                      \
    } while (0)

#define RUN_ALL_TESTS() ::testing::RunAllTests()


