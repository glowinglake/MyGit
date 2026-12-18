#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <optional>
#include <cassert>
#include <cstring>
#include <map>
#include <filesystem>

using namespace std;

class kvstore {
  private:
  map<string, string> store;
  public:
  kvstore() {};
  int size() {return store.size();}
  bool put(string& k, string& v, bool overwrite) {
    if (k.empty()) {
      return false;
    }
    if (store.count(k)) {
      if (overwrite) {
        store[k] = v;
        return true;
      } else {
        return false;
      } 
    } else {
      store[k] = v;
      return true;
    }
  };
  optional<string> get(string& k) {
    if (store.count(k)) {
      return store[k];
    } else {
      return nullopt;
    }
  };
  string encodeNumberToString(int n) {
    string str;
    str.append(reinterpret_cast<char*>(&n), sizeof(int));
    return str;
  }
  bool serializeFile(string&& file) {
    ofstream of(file);
    if(!of.is_open()) {
      return false;
    }
    of << encodeNumberToString(store.size());
    for (auto& [k, v]: store) {
      of << encodeNumberToString(k.length());
      of << k;
      of << encodeNumberToString(v.length());
      if (v.length() > 0) {
        of << v;
      }
    }
    of.close();
    return true;
  }
  bool recoverFromFile(string&& file) {
    ifstream ifs(file);
    if(!ifs.is_open()) {
      return false;
    }
    store.clear();
    int holder;
    ifs.read(reinterpret_cast<char*>(&holder), sizeof(int));
    for (int i=0; i<holder; i++) {
      ifs.read(reinterpret_cast<char*>(&holder), sizeof(int));
      string key;
      key.resize(holder);
      ifs.read(&key[0], holder);

      ifs.read(reinterpret_cast<char*>(&holder), sizeof(int));
      string value;
      if (holder > 0) {
        value.resize(holder);
        ifs.read(&value[0], holder);
      }
      store[key] = value;
    }
    return true;
  }
  string serialize() {
    string buf;
    encodeNumber(buf, store.size());
    if (store.size() > 0) {
      for (auto& [k, v]: store) {
        encodeNumber(buf, k.length());
        encodeString(buf, k);

        encodeNumber(buf, v.length());
        if (v.length() > 0) {
          encodeString(buf, v);
        }
      }
    }
    return buf;
  };
  void recover(string& s) {
    store.clear();
    long i = 0;
    int sz = decodeNumber(s, i);
    for (int cnt=0; cnt<sz; cnt++) {
      int kl = decodeNumber(s, i);
      string key = decodeString(s, i, kl);

      int vl = decodeNumber(s, i);
      string value;
      if (vl > 0) {
        value = decodeString(s, i, vl);
      }
      store[key] = value;
    }
  };

  void encodeNumber(string& buf, int n) {
    char num[sizeof(int)];
    memcpy(num, reinterpret_cast<char*>(&n), sizeof(n));
    buf.append(num, sizeof(int));
  }
  void encodeString(string& buf, const string& s) {
    buf.append(s);
  }
  int decodeNumber(string& s, long& pos) {
    char num[sizeof(int)];
    memcpy(num, s.data() + pos, sizeof(int));
    pos += sizeof(int);
    return *reinterpret_cast<int*>(num);

  }
  string decodeString(string& s, long& pos, int length) {
    string res = s.substr(pos, length);
    pos += length;
    return res;
  }

  // todo serialize and recover from disk file
};

int main() {
    {
      // basic kvstore
      cout<<"basic test"<<endl;
      kvstore kv;
      kv.serializeFile("f");
      kvstore kv2;
      kv2.recoverFromFile("f");
      assert(kv.size() == 0);
      string k1="k1", v1="v1";
      kv.put(k1, v1, false);
      assert(kv.size() == 1);
      assert(kv2.size() == 0);
    }
    {
      // duplicate key, override
      cout<<"duplicate test"<<endl;
      kvstore kv;
      string k1="k1", v1="v1";
      assert(kv.put(k1, v1, false) == true);
      assert(kv.put(k1, v1, false) == false);
      assert(kv.put(k1, v1, true) == true);
      string v2="v2";
      assert(kv.put(k1, v2, true) == true);
      assert(kv.get(k1).value() == v2);
    }
    {
      // key /value with weird charaters / contents
      cout<<"weird chars test"<<endl;
      kvstore kv;
      string k1="k1:12-$\:", v1="v1:34|";
      string k2="k2:-", v2="v2%$&";
      assert(kv.put(k1, v1, false) == true);
      assert(kv.put(k2, v2, false) == true);
      assert(kv.get(k1).value() == v1);
      assert(kv.get(k2).value() == v2);
      kv.serializeFile("fff");
      kvstore kv2;
      assert(kv2.recoverFromFile("fff") == true);
      assert(kv2.size() == 2);
      assert(kv2.get(k1).value() == v1);
      assert(kv2.get(k2).value() == v2);
    }

    {
      // large number of keys
      cout<<"large num of keys"<<endl;
      int n = 100000;
      kvstore kv;
      for (int i=0; i<n; i++) {
        string k = to_string(i);
        string v = to_string(i+2);
        kv.put(k, v, false);
      }
      assert(kv.size()==n);
      for (int i=0; i<n; i++) {
        string k = to_string(i);
        
        assert(kv.get(k).value() == to_string(i+2));
      }
    }
    return 0;
}