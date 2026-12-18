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
using namespace std;

template <typename T>
class LRU {
  private:
  int capacity; 
  list<pair<string, T>> cache; // pair of key and value
  unordered_map<string, typename list<pair<string, T>>::iterator> keyToLocation; 
  mutex mu;
  public:
  LRU(int cap): capacity(cap) {
    if (cap <= 0) {
      throw runtime_error("bad capacity " + to_string(cap));
    }
  }
  // set() sets or overrides the value t for the given key
  void set(const string& key, const T& t) {
    lock_guard<mutex> lock(mu);
    auto it = keyToLocation.find(key);
    if (it != keyToLocation.end()) {
      cache.erase(it->second);
      keyToLocation.erase(key);
    }
    cache.push_front(make_pair(key, t));
    keyToLocation[key] = cache.begin();
    // evict item if above capacity
    if (cache.size() > capacity) {
      auto last = cache.rbegin();
      keyToLocation.erase(last->first);
      cache.pop_back();
    }
  }

  optional<T> get(const string& key) {
    lock_guard<mutex> lock(mu);
    auto it = keyToLocation.find(key);
    if (it == keyToLocation.end()) {
      return nullopt;
    }
    auto res = it->second;
    cache.push_front(*res);
    
    cache.erase(it->second);

    keyToLocation[key] = cache.begin();
    return cache.begin()->second;
  }

  bool del(const string& key) {
    lock_guard<mutex> lock(mu);
    auto it = keyToLocation.find(key);
    if (it == keyToLocation.end()) {
      return false;
    }
  
    auto listIterator = it->second;
    cache.erase(listIterator);
    keyToLocation.erase(key);
    return true;
  }
  
};

template <typename T>
class ShardedLRU {
  private:
  vector<LRU<T>> lrus;
  int getShard(const string& key) {
    return hash<string>()(key) % lrus.size();
  }
  public:
  ShardedLRU(int shard, int capacity) {
    if (capacity % shard != 0) {
      throw runtime_error("shard size must match capacity");
    }
    int perShardCap = capacity / shard;
    for (int i=0; i<shard; i++) {
      lrus.emplace_back(LRU<T>(perShardCap));
    }
  }
  void set(const string& key, T v) {
    int h = getShard(key);
    lrus[h].set(key, v);
  }
  optional<T> get(const string &key) {
    int h = getShard(key);
    lrus[h].get(key);
  }

  bool del(const string& key) {
    int h = getShard(key);
    return lrus[h].del(key);
  }
};


int main() {
  // Test 1: Basic functionality
  {
    std::cout << "Test 1: Basic Set/Get" << std::endl;
    LRU<int> lru(2);
    lru.set("1", 1);
    assert(lru.get("1").has_value());
    assert(lru.get("1").value() == 1);
    assert(!lru.get("2").has_value());
  }

  // Test 2: Eviction
  {
    std::cout << "Test 2: Eviction" << std::endl;
    LRU<int> lru(2);
    lru.set("1", 1);
    lru.set("2", 2);
    lru.set("3", 3); // Should evict "1"
    assert(!lru.get("1").has_value());
    assert(lru.get("2").value() == 2);
    assert(lru.get("3").value() == 3);
  }

  // Test 3: Get updates MRU
  {
    std::cout << "Test 3: Get updates MRU" << std::endl;
    LRU<int> lru(2);
    lru.set("1", 1);
    lru.set("2", 2);
    lru.get("1"); // "1" becomes MRU
    lru.set("3", 3); // Should evict "2" (LRU)
    assert(lru.get("1").value() == 1);
    assert(!lru.get("2").has_value());
    assert(lru.get("3").value() == 3);
  }

  // Test 4: Update existing key
  {
    std::cout << "Test 4: Set updates value and MRU" << std::endl;
    LRU<int> lru(2);
    lru.set("1", 1);
    lru.set("2", 2);
    lru.set("1", 100); // Update "1", it becomes MRU
    lru.set("3", 3); // Should evict "2"
    assert(lru.get("1").value() == 100);
    assert(!lru.get("2").has_value());
    assert(lru.get("3").value() == 3);
  }

  // Test 5: Capacity 1
  {
    std::cout << "Test 5: Single capacity" << std::endl;
    LRU<int> lru(1);
    lru.set("1", 1);
    assert(lru.get("1").value() == 1);
    lru.set("2", 2); // Evicts "1"
    assert(!lru.get("1").has_value());
    assert(lru.get("2").value() == 2);
  }
  
  std::cout << "All tests passed!" << std::endl;
  return 0;
}