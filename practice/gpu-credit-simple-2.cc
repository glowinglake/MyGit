#include <cstdlib>
#include <iostream>
#include <iterator>
#include <locale>
#include <map>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <string>
#include <optional>
#include <algorithm>
#include <mutex>
#include <cassert>
#include <vector>
#include <memory>
#include <variant>
#include <fstream>
#include <filesystem>
#include <unordered_set>
#include <list>
#include <functional>
using namespace std;
class GPUcredit {
private:
  map<int, float> credits;  // expireTs -> total credit at that time

  void evictExpired(int now) {
    // erase all entries with expireTs < now
    credits.erase(credits.begin(), credits.lower_bound(now));
  }

public:
  bool add(float credit, int expireTs, int now) {
    if (credit <= 0 || expireTs <= now) return false;
    credits[expireTs] += credit;  // O(log n), auto-merges
    return true;
  }

  bool use(int now, float credit) {
    if (credit <= 0) return false;
    evictExpired(now);
    
    // Check if enough total credit
    float total = 0;
    for (auto& [ts, amt] : credits) {
      total += amt;
      if (total >= credit) break;
    }
    if (total < credit) return false;

    // Deduct from earliest-expiring first
    auto it = credits.begin();
    while (credit > 0 && it != credits.end()) {
      if (it->second <= credit) {
        credit -= it->second;
        it = credits.erase(it);  // O(log n) amortized
      } else {
        it->second -= credit;
        credit = 0;
      }
    }
    return true;
  }
  
  float balance(int now) {
    evictExpired(now);
    float total = 0;
    for (auto& [ts, amt] : credits) total += amt;
    return total;
  }
};


int main() {
  
  return 0;
}