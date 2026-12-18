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

class ResumableIterator {
  vector<string> fileNames;
  int fileIndex;
  int lineIndex;
  ifstream file;
  public:
  ResumableIterator(const vector<string>& files): fileNames(files), fileIndex(0), lineIndex(0) {};

  optional<string> next() {
    if (fileNames.size() == fileIndex) {
      return nullopt;
    }
    if (file.is_open()) {
      // just return next line if available
      string line;
      if (getline(file, line)) {
        lineIndex++;
        return line;
      } else {
        lineIndex = 0;
        fileIndex++;
        file.close();
        return next();
      }
    } else {
      file.open(fileNames[fileIndex]);
      if (!file.is_open()) {
        throw runtime_error("can't open file "+fileNames[fileIndex]);
      }
      lineIndex = 0;
      return next();
    }
  }

  string getState() {
    // serialize fileIndex, lineIndex, list of fileNames
    string result = to_string(fileIndex) + '|' + to_string(lineIndex);
    for (auto& f : fileNames) {
      result += '|' + f; 
    }
    cout<< "getState "<< result<<endl;
    return result;
  }

  bool setState(string& state) {
    file.close();
    // open the ifstream to index file and lines
    int i = state.find('|');
    fileIndex = stoi(state.substr(0, i));
    string remain = state.substr(i+1);
    if (remain.find('|') == string::npos) {
      // no fileNames
      fileIndex = 0;
      lineIndex = 0;
      return false; 
    }
    int j = remain.find('|');
    lineIndex = stoi(remain.substr(0, j));
    string fileNamesStr = remain.substr(j+1);
    fileNames = getFileNames(fileNamesStr);

    // open the file and move to line
    if (fileIndex >= fileNames.size()) {
      cout<< "set state : iterator already reached end "<< endl;
      return false;
    }
    file.open(fileNames[fileIndex]);
    if (!file.is_open()) {
      cout<< "setstate cant open file "<< fileNames[fileIndex] << endl;
      return false;
    }
    string line;
    for (int c=0; c<lineIndex; c++) {
      getline(file, line);
    }
    return true;
  }

  vector<string> getFileNames(string fileNameStr) {
    // split by | and fill the vector
    vector<string> fileNames;
    while (1) {
      int pos = fileNameStr.find('|');
      if (pos == string::npos) {
        fileNames.push_back(fileNameStr);
        break;
      } else {
        string f = fileNameStr.substr(0, pos);
        fileNameStr = fileNameStr.substr(pos+1);
        fileNames.push_back(f);
      }
    }
    return fileNames;
  };
};

void createFile(int i) {
  ofstream of(to_string(i));
  for (int x=0; x<i; x++) {
    of << to_string(x) << endl;
  }
}

int main() {
  {
    ResumableIterator it({"bad.txt"});
    try {
      it.next();
    } catch (runtime_error e) {
      cout<< "caught bad file" << endl;
    }
  }
  createFile(0);
  createFile(1);
  createFile(2);
  createFile(3);
  {
    // 3 file iterator
    ResumableIterator it({"1", "2", "3"});
    while (1) {
      optional<string> l = it.next();
      if (l == nullopt) break;
      cout<< l.value() << " ";
    }
    
    cout<<" finished 3 file iteration" << endl;
  }
  {
    // test state set/resume
    ResumableIterator it({"1", "2", "3"});
    it.next();
    string state = it.getState();

    ResumableIterator it2({});
    it2.setState(state);
    while (1) {
      optional<string> l = it2.next();
      if (l == nullopt) break;
      cout<< l.value() << " ";
    }
    
    cout<<" finished 3 file iteration with state set/resume" << endl;
  }
  {
    // test state set/resume after exhausted iteration
    ResumableIterator it({"1", "2", "3"});
    while (1) {
      optional<string> l = it.next();
      if (l == nullopt) break;
    }
    string state = it.getState();
    ResumableIterator it2({});
    assert(it2.setState(state) == false);
    assert(it2.next() == nullopt);
    cout<< " set/resume after exhausted iteration " << endl;
  }
  {
    // 4 file iterator, first file empty
    ResumableIterator it({"0", "1", "2", "3"});
    while (1) {
      optional<string> l = it.next();
      if (l == nullopt) break;
      cout<< l.value() << " ";
    }
    
    ResumableIterator it2({"0", "1", "2", "0", "2", "3", "0"});
    while (1) {
      optional<string> l = it2.next();
      if (l == nullopt) break;
      cout<< l.value() << " ";
    }
    cout<<" finished 4 file iteration" << endl;
  }
  return 0;
}