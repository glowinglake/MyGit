#include <iostream>
#include <vector>
#include <string>
#include <assert.h>

using namespace std;

vector<string> split(string v) {
  vector<string> res;
  auto pos = v.find('+');
  auto base = 0;
  while (pos != string::npos) {
    res.push_back(v.substr(base, pos - base));
    base = pos + 1;
    pos = v.find('+', base); 
  }
  res.push_back(v.substr(base));
  return res;
}

int main() {
    auto res1 = split("A+B");
    assert(res1.size() == 2 && res1[0] == "A" && res1[1] == "B");
    auto res2 = split("A");
    assert(res2.size() == 1 && res2[0] == "A");
    auto res3 = split("A+");
    assert(res3.size() == 2 && res3[0] == "A" && res3[1] == "");
    auto res4 = split("+A");
    assert(res4.size() == 2 && res4[0] == "" && res4[1] == "A");
    auto res5 = split("A++B");
    assert(res5.size() == 3 && res5[0] == "A" && res5[1] == "" && res5[2] == "B");
    auto res6 = split("");
    assert(res6.size() == 1 && res6[0] == "");
    cout << "All tests passed!" << endl;
    return 0;
}
