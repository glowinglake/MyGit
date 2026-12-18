#include <cstdlib>
#include <iostream>
#include <iterator>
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
using namespace std;

class ResumableDataIterator {
  private:
  vector<string>& data;
  size_t index;
  public:
  ResumableDataIterator(vector<string>& d): data(d), index(0) {};
  optional<string> next() {
    if (index >= data.size()) {
      return nullopt;
    }
    int i = index++;
    return data[i];
  }
  void setState(const string& state) {
    size_t i;
    try {
      i = stoul(state);
    } catch (...) {
      throw runtime_error("setstate: bad state " + state);
    }
    if (i > data.size()) {
      throw runtime_error("setstate: out of bound " + state);
    }
    index = i;
  }
  string getState() {
    return to_string(index);
  }
};

int main() {
  vector<string> dt = {"a", "b", "", "a/b", "c\d\\e","c"};
  vector<string> empty = {};
  {
    // Basic test: iterate all elements and verify values
    ResumableDataIterator it(dt);
    assert(it.next() == "a");
    assert(it.next() == "b");
    assert(it.next() == "");
    assert(it.next() == "a/b");
    assert(it.next() == "c\d\\e");
    assert(it.next() == "c");
    assert(it.next() == nullopt);
    // Resume from iterator that already reached end
    ResumableDataIterator it2(dt);
    it2.setState(it.getState());
    assert(it2.next() == nullopt);
  }
  {
    // Resume test: skip first element, verify remaining
    ResumableDataIterator it(dt);
    assert(it.next() == "a");
    ResumableDataIterator it2(dt);
    it2.setState(it.getState());
    assert(it2.next() == "b");
    assert(it2.next() == "");
    assert(it2.next() == "a/b");
    assert(it2.next() == "c\d\\e");
    assert(it2.next() == "c");
    assert(it2.next() == nullopt);
  }
  {
    // Empty iterator test with state resume
    ResumableDataIterator it(empty);
    ResumableDataIterator it3(empty);
    it3.setState(it.getState());
    assert(it3.next() == nullopt);
    assert(it.next() == nullopt);
    ResumableDataIterator it2(empty);
    it2.setState(it.getState());
    assert(it2.next() == nullopt);
  }
  {
    // Bad state tests
    ResumableDataIterator it(dt);
    bool caught = false;
    try { it.setState("bad state"); } catch (...) { caught = true; }
    assert(caught);

    caught = false;
    try { it.setState("-1"); } catch (...) { caught = true; }
    assert(caught);

    caught = false;
    try { it.setState("999"); } catch (...) { caught = true; }
    assert(caught);
  }

  return 0;
}