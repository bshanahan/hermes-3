#include "gtest/gtest.h"

#include "../../include/reflection_table.hxx"

#include <cmath>
#include <fstream>
#include <string>

namespace {
/// Write a table to a file in the test directory and return its path
std::string writeTable(const std::string& name, const std::string& content) {
  const std::string path = ::testing::TempDir() + "hermes_reflection_" + name + ".dat";
  std::ofstream file(path);
  file << content;
  return path;
}

/// T = 1, 10, 100 eV; S = 0, 2; M = 0, 1.
/// R_N = 0.1 * (iT + 1) + 0.01 * iS + 0.001 * iM
/// R_E = 2 * R_N
const std::string table_3x2x2 = R"(# A test table
# second comment line
3 2 2
1 10 100
0 2
0 1
0.100 0.101 0.110 0.111
0.200 0.201 0.210 0.211
0.300 0.301 0.310 0.311
0.200 0.202 0.220 0.222
0.400 0.402 0.420 0.422
0.600 0.602 0.620 0.622
)";

BoutReal expectedRN(BoutReal iT, BoutReal iS, BoutReal iM) {
  return 0.1 * (iT + 1) + 0.01 * iS + 0.001 * iM;
}
} // namespace

TEST(ReflectionTableTest, DefaultIsEmpty) {
  ReflectionTable table;
  EXPECT_TRUE(table.empty());
  EXPECT_THROW(table.lookup(1.0, 0.0, 0.0), BoutException);
}

TEST(ReflectionTableTest, Entries) {
  ReflectionTable table(writeTable("entries", table_3x2x2));
  ASSERT_FALSE(table.empty());

  const BoutReal T[] = {1., 10., 100.};
  for (int it = 0; it < 3; it++) {
    for (int is = 0; is < 2; is++) {
      for (int im = 0; im < 2; im++) {
        const auto r = table.lookup(T[it], 2.0 * is, 1.0 * im);
        EXPECT_NEAR(r.fraction, expectedRN(it, is, im), 1e-14);
        EXPECT_NEAR(r.energy, 2 * expectedRN(it, is, im), 1e-14);
      }
    }
  }
}

TEST(ReflectionTableTest, LinearInLogT) {
  ReflectionTable table(writeTable("logt", table_3x2x2));
  // sqrt(10 * 100) is half way between 10 and 100 in log T
  const auto r = table.lookup(std::sqrt(10. * 100.), 0.0, 0.0);
  EXPECT_NEAR(r.fraction, 0.25, 1e-14);
  // A quarter of the way from 1 to 10
  const auto q = table.lookup(std::pow(10., 0.25), 0.0, 0.0);
  EXPECT_NEAR(q.fraction, 0.125, 1e-14);
}

TEST(ReflectionTableTest, Trilinear) {
  ReflectionTable table(writeTable("trilinear", table_3x2x2));
  // The test table is linear in iT, iS and iM, so trilinear interpolation is exact
  const BoutReal u = 0.3, v = 0.6, w = 0.8;
  const auto r = table.lookup(std::pow(10., 1 + u), 2 * v, w);
  EXPECT_NEAR(r.fraction, expectedRN(1 + u, v, w), 1e-14);
  EXPECT_NEAR(r.energy, 2 * expectedRN(1 + u, v, w), 1e-14);
}

TEST(ReflectionTableTest, NearestOutside) {
  ReflectionTable table(writeTable("outside", table_3x2x2));
  EXPECT_NEAR(table.lookup(0.01, -1.0, -1.0).fraction, expectedRN(0, 0, 0), 1e-14);
  EXPECT_NEAR(table.lookup(1e4, 10.0, 5.0).fraction, expectedRN(2, 1, 1), 1e-14);
  EXPECT_NEAR(table.lookup(0.0, 0.0, 0.0).fraction, expectedRN(0, 0, 0), 1e-14);
  EXPECT_NEAR(table.lookup(10.0, 7.0, 0.0).fraction, expectedRN(1, 1, 0), 1e-14);
}

TEST(ReflectionTableTest, SingleEntryAxes) {
  // A table for neutrals only: one S and one M
  ReflectionTable table(writeTable("single", "2 1 1\n1 100\n0\n0\n0.5 0.7\n0.8 1.0\n"));
  const auto r = table.lookup(10.0, 3.0, 2.0);
  EXPECT_NEAR(r.fraction, 0.6, 1e-14);
  EXPECT_NEAR(r.energy, 0.9, 1e-14);
}

TEST(ReflectionTableTest, Errors) {
  EXPECT_THROW(ReflectionTable("/nonexistent/hermes/table.dat"), BoutException);
  // One temperature only
  EXPECT_THROW(ReflectionTable(writeTable("e1", "1 1 1\n1\n0\n0\n0.5\n0.5\n")),
               BoutException);
  // Fewer values than the header says
  EXPECT_THROW(ReflectionTable(writeTable("e2", "2 1 1\n1 10\n0\n0\n0.5 0.5\n0.5\n")),
               BoutException);
  // More values than the header says
  EXPECT_THROW(
      ReflectionTable(writeTable("e3", "2 1 1\n1 10\n0\n0\n0.5 0.5\n0.5 0.5 0.5\n")),
      BoutException);
  // Temperatures not increasing
  EXPECT_THROW(ReflectionTable(writeTable("e4", "2 1 1\n10 1\n0\n0\n0.5 0.5\n0.5 0.5\n")),
               BoutException);
  // Temperature not positive
  EXPECT_THROW(ReflectionTable(writeTable("e5", "2 1 1\n0 1\n0\n0\n0.5 0.5\n0.5 0.5\n")),
               BoutException);
  // R_N above 1
  EXPECT_THROW(ReflectionTable(writeTable("e6", "2 1 1\n1 10\n0\n0\n0.5 1.5\n0.5 0.5\n")),
               BoutException);
  // R_E negative
  EXPECT_THROW(
      ReflectionTable(writeTable("e7", "2 1 1\n1 10\n0\n0\n0.5 0.5\n0.5 -0.5\n")),
      BoutException);
}
