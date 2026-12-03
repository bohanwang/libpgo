#include <gtest/gtest.h>

#include "basicAlgorithms.h"

#include <cmath>
#include <map>
#include <set>
#include <string>

using pgo::BasicAlgorithms::findClosestElementInMap;
using pgo::BasicAlgorithms::findClosestElementInSet;
using pgo::BasicAlgorithms::findClosestRealInMap;
using pgo::BasicAlgorithms::findClosestRealInSet;

TEST(BasicAlgorithmsGTest, FindClosestRealInSetCoversTheWholeRange)
{
  const std::set<double> empty;
  EXPECT_TRUE(findClosestRealInSet(empty, 1.0) == empty.end());

  const std::set<double> values = { 1.0, 2.0, 4.0 };
  const std::pair<double, double> cases[] = {
    { -10.0, 1.0 }, { 1.0, 1.0 }, { 1.4, 1.0 }, { 1.6, 2.0 }, { 2.0, 2.0 }, { 2.9, 2.0 }, { 3.1, 4.0 }, { 4.0, 4.0 }, { 4.5, 4.0 }, { 100.0, 4.0 },
  };
  for (const auto &[query, expected] : cases) {
    const auto it = findClosestRealInSet(values, query);
    ASSERT_TRUE(it != values.end()) << "query " << query;
    EXPECT_EQ(*it, expected) << "query " << query;
  }

  // above every key: the answer is the largest key, never end()
  const std::set<int> negatives = { -5, -4, -3 };
  for (int query : { -2, 0, 3, 1000 }) {
    const auto it = findClosestRealInSet(negatives, query);
    ASSERT_TRUE(it != negatives.end()) << "query " << query;
    EXPECT_EQ(*it, -3) << "query " << query;
  }
}

TEST(BasicAlgorithmsGTest, FindClosestRealInMapCoversTheWholeRange)
{
  const std::map<double, std::string> empty;
  EXPECT_TRUE(findClosestRealInMap(empty, 1.0) == empty.end());

  const std::map<double, std::string> values = { { 1.0, "a" }, { 2.0, "b" }, { 4.0, "c" } };
  const std::pair<double, const char *> cases[] = {
    { -10.0, "a" }, { 1.0, "a" }, { 1.6, "b" }, { 2.9, "b" }, { 3.1, "c" }, { 4.0, "c" }, { 100.0, "c" },
  };
  for (const auto &[query, expected] : cases) {
    const auto it = findClosestRealInMap(values, query);
    ASSERT_TRUE(it != values.end()) << "query " << query;
    EXPECT_EQ(it->second, expected) << "query " << query;
  }

  const std::map<int, int> negatives = { { -5, 0 }, { -4, 1 }, { -3, 2 } };
  for (int query : { -2, 0, 3, 1000 }) {
    const auto it = findClosestRealInMap(negatives, query);
    ASSERT_TRUE(it != negatives.end()) << "query " << query;
    EXPECT_EQ(it->first, -3) << "query " << query;
  }
}

TEST(BasicAlgorithmsGTest, FindClosestElementUsesTheGivenDistance)
{
  // distance that only looks at the integer part
  auto floorDistance = [](double a, double b) { return std::abs(std::floor(a) - std::floor(b)); };
  const std::set<double> values = { 1.9, 3.1 };
  EXPECT_EQ(*findClosestElementInSet(values, 2.95, floorDistance), 1.9);
  EXPECT_EQ(*findClosestElementInSet(values, 9.0, floorDistance), 3.1);
  const std::map<double, int> map = { { 1.9, 0 }, { 3.1, 1 } };
  EXPECT_EQ(findClosestElementInMap(map, 2.95, floorDistance)->second, 0);
  EXPECT_EQ(findClosestElementInMap(map, 9.0, floorDistance)->second, 1);
}
