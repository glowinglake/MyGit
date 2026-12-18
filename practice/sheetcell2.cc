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
using namespace std;

class Sheet {
private:
vector<string> split(string v) {
  vector<string> res;
  int pos;
  while ((pos = v.find('+')) != string::npos) {
    string c = v.substr(0, pos);
    v = v.substr(pos + 1);
    res.push_back(c);
  }
  res.push_back(v);
  return res;
}
unordered_map<string, int> values;
unordered_map<string, vector<string>> sums; // A=B+C, A=>{B, C}
unordered_map<string, unordered_set<string>> inverse; // A=B+C, {B=>{A}, C=>{A}}
unordered_map<string, int> cache;

bool hasLoopsInternal(const string& current, unordered_set<string>& visited) {
  if (visited.count(current)) {
    return true;
  }
  visited.insert(current);
  for (auto& s: sums[current]) {
    if (hasLoopsInternal(s, visited)) {
      return true;
    }
  }
  visited.erase(current);
  return false;
}
bool hasLoops(const string& orig, const vector<string>& sums) {
  unordered_set<string> visited;
  visited.insert(orig);
  for (auto& s : sums) {
    if (hasLoopsInternal(s, visited)) {
      return true;
    }
  }
return false;
}

void invalidateCache(const string& cell) {
  cache.erase(cell);
  for (auto inv : inverse[cell]) {
    invalidateCache(inv);
  }
}
public:
bool setCell(const string& cell, const string& value) {
  // overrides the value if the cell already has value
  // value can be an int or a formula: e.g. "=A1+B2+C3"

  // TODO: check cell/value name is formatted
  if (value.starts_with('=')) {
    vector<string> sum = split(value.substr(1));
    // TODO(optional): validate all cells exist in either maps if there is no-default value in cell. 

    // TODO: loop detection
    if (hasLoops(cell, sum)) {
      return false;
    }

    // invalidate all cells using inverse map
    invalidateCache(cell);
    // reset inverse, sums
    for (auto dep: sums[cell]) {
      inverse[dep].erase(cell);
    }
    sums[cell] = sum;
    for (auto dep: sums[cell]) {
      inverse[dep].insert(cell);
    }
    values.erase(cell);
    return true;
  }

  // value is an integer
  try {
    int v = stoi(value);
    values[cell] = v;
    // invalidate all cells using inverse map
    invalidateCache(cell);
    for (auto dep : sums[cell]) {
      inverse[dep].erase(cell);
    }
    sums.erase(cell);
    return true;
  } catch (...) {
    cout<< "bad value " << value << endl;
    return false;
  }
}
int getCell(const string& cell) {
  if (cache.find(cell) != cache.end()) {
    return cache.at(cell);
  }
  auto it = values.find(cell);
  if (it != values.end()) {
    return it->second;
  }
  auto itSum = sums.find(cell);
  if (itSum == sums.end()) {
    throw runtime_error("getCell: find non existing cell " + cell);
  }
  auto& sum = itSum->second;
  int res = 0;
  for (auto& s : sum) {
    res += getCell(s);
  }
  cache[cell] = res;
  return res;
}
};

int main() {
  {
    // basic test 1: non exist cell get
    Sheet sheet;
    bool thrown = false;
    try {
      sheet.getCell("A1");
    } catch (...) {
      thrown  = true;
    }
    assert(thrown);
  }
  {
    // basic test 2
    Sheet sheet;
    sheet.setCell("A1", "123");
    assert(sheet.getCell("A1") == 123);
    sheet.setCell("A1", "456");
    assert(sheet.getCell("A1") == 456);
    sheet.setCell("A2", "1");
    sheet.setCell("B1", "2");
    sheet.setCell("B2", "=A1+A2+B1");
    assert(sheet.getCell("B2") == 459);
    cout<< "pass basic test 2" << endl;
  }
  {
    // single sum A1=A2
  }
  {
    // multiple hops: A1=A2+A3, A2=A4+A3
    Sheet sheet;
    sheet.setCell("A", "=B+C");
    sheet.setCell("B", "=D+C");
    sheet.setCell("C", "3");
    sheet.setCell("D", "-7");
    assert(sheet.getCell("A") == -1);
    assert(sheet.getCell("B") == -4);   
    (sheet.setCell("B", "=C") == true);
    
    assert(sheet.getCell("A") == 6);
    assert(sheet.getCell("B") == 3); 
    sheet.setCell("C", "-1");
    assert(sheet.getCell("A") == -2);
    assert(sheet.getCell("B") == -1); 
    cout<<"pass multiple hop"<<endl;
  }
  {
    Sheet sheet;
    sheet.setCell("C", "3");
    sheet.setCell("D", "-7");
    sheet.setCell("A", "=D");
    assert(sheet.getCell("A") == -7);
    sheet.setCell("A", "=C");
    assert(sheet.getCell("A") == 3);
    cout<<"pass cache test"<<endl;
  }
  {
    // loop detection
    Sheet sheet;
    assert(sheet.setCell("A1", "=A2+A3") == true);
    assert(sheet.setCell("A2", "=A1+A3") == false);
    assert(sheet.setCell("A3", "=A2+A1") == false);
    assert(sheet.setCell("A3", "=A3+A2") == false);
    assert(sheet.setCell("A3", "=A3") == false);
    cout<< "pass loop detection" << endl;
  }
  {
    
  }
  return 0;
}