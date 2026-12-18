#include <iostream>
#include <map>
#include <unordered_map>
#include <string>
#include <optional>
#include <cassert>
using namespace std;

class TimeBaseKV {
  private:
  unordered_map<string, map<int, string>> store; // key => {epoch => value ... }
  bool checkInput(string& key, string& value, int epoch) {
    if (key.empty()) {
      return false;
    }
    // might want to check epoch is in some range
    return true;
  }
  public:
  TimeBaseKV(){};

  // set k/v based on epoch time, return true if set is successful
  // return false if the same key+epoch is alraedy in the store, as we do not allow override
  bool set(string& key, string& value, int epoch) {
    if (!checkInput(key, value, epoch)) {
      return false;
    }
    if (store.count(key) && store[key].count(epoch)) {
      return false;
    }
    store[key][epoch] = value;
    return true;
  }

  // retrieve the value for the given key with largest timestamp is less or eq to epoch
  optional<string> get(string& key, int epoch) {
    if (store.count(key) == 0) {
      return nullopt;
    }
    auto it = store[key].upper_bound(epoch);
    if (it == store[key].begin()) {
      return nullopt;
    }
    it--;
    return it->second;
  }

};

// To execute C++, please define "int main()"
int main() {
  string k1 = "k1", v1 = "v1";
  // basic test
  {
    TimeBaseKV kv;
    assert(kv.get(k1, 1) == nullopt);
    assert(kv.set(k1, v1, 1) == true);
    assert(kv.get(k1, 1).value() == v1);
    assert(kv.get(k1, 10).value() == v1);
    assert(kv.get(k1, 0).has_value() == false);
  }
  return 0;
}
