/*
LeetCode 271 (Extended): Encode and Decode Strings with Key-Value Pairs

Design an algorithm to serialize and deserialize a map of string key-value pairs.
The serialization should convert the map into a single string, and deserialization
should reconstruct the original map from the string.

Both keys and values can contain ANY characters including:
- Special characters (: = , ; etc.)
- Newlines (\n)
- Quotes (" ')
- Null characters
- Any delimiter you might think of

Implement the Codec class:
- Codec() Initializes the object
- string serialize(map<string, string>& dict) Encodes the map to a single string
- map<string, string> deserialize(string s) Decodes the string back to the original map

Example 1:
Input: dict = {{"name", "John:Doe"}, {"city", "New,York"}}
Output: {{"name", "John:Doe"}, {"city", "New,York"}}
Explanation: 
string encoded = codec.serialize(dict);
map<string, string> decoded = codec.deserialize(encoded);
// decoded equals dict

Example 2:
Input: dict = {{"key:1", "val=ue"}, {"k\ney", "v"}}
Output: {{"key:1", "val=ue"}, {"k\ney", "v"}}

Example 3:
Input: dict = {}
Output: {}

Example 4:
Input: dict = {{"", ""}, {"a", ""}, {"", "b"}}
Output: {{"", ""}, {"a", ""}, {"", "b"}}

Constraints:
- 0 <= dict.size() <= 1000
- 0 <= key.length, value.length <= 1000
- Keys and values can contain any ASCII characters (0-127)
- deserialize(serialize(dict)) must equal dict
- All keys in the map are unique
*/

#include <iostream>
#include <map>
#include <string>
#include <cassert>
#include <sstream>

using namespace std;

class Codec {
public:
    // Encodes a map of strings to a single string.
    string serialize(map<string, string>& dict) {
        // TODO: Implement your serialization logic here
        string result;
        encodeNumber(result, dict.size());
        for (auto& [k, v] : dict) {
            encodeNumber(result, k.size());
            if (k.size() > 0) {
                encodeString(result, k);
            }
            encodeNumber(result, v.size());
            if (v.size() > 0) {
                encodeString(result, v);
            }
        }
        return result;
    }
    
    // Decodes a single string to a map of strings.
    map<string, string> deserialize(string s) {
        // TODO: Implement your deserialization logic here
        map<string, string> m;
        int pos = 0;
        int n = decodeNumber(s, pos);
        for (int i=0; i<n; i++) {
            int klen = decodeNumber(s, pos);
            string k = "";
            if (klen > 0) {
                k = decodeString(s, pos, klen);
            }
            int vlen = decodeNumber(s, pos);
            string v = "";
            if (vlen>0) {
                v = decodeString(s, pos, vlen);
            }
            m[k] = v;
        }
        return m;        
    }

    void encodeNumber(string& s, int a) {
        char* c = reinterpret_cast<char*>(&a);
        s.append(c, sizeof(int));        
    }
    int decodeNumber(const string& s, int& idx) {
      int res;
      memcpy(reinterpret_cast<char*>(&res), s.data() + idx, sizeof(int));
      idx += sizeof(idx);
      return res;
    }
    void encodeString(string& buf, const string& str) {
      buf.append(str);
    }
    void decodeString(string& buf, int len, int idx, string& str) {
      str.reserve(len);
      memcpy(str.data(), buf.data() + idx, len);
      return;
    }

private:
void encodeNumber(string& s, int a) {
    char* p = reinterpret_cast<char*>(&a);
    s.append(p, sizeof(int));
}
int decodeNumber(string& s, int& pos) {
    int *p = reinterpret_cast<int*>(s.data() + pos);
    pos += sizeof(int);
    return *p;
}
void encodeString(string& s, const string& newStr) {
    s.append(newStr);
}
string decodeString(const string& s, int& pos, int len) {
    string res = s.substr(pos, len);
    pos += len;
    return res;
}
};

// Helper function to compare maps
bool mapsEqual(const map<string, string>& m1, const map<string, string>& m2) {
    if (m1.size() != m2.size()) return false;
    for (const auto& pair : m1) {
        auto it = m2.find(pair.first);
        if (it == m2.end() || it->second != pair.second) {
            return false;
        }
    }
    return true;
}

// Helper function to print map
void printMap(const map<string, string>& dict) {
    cout << "{";
    bool first = true;
    for (const auto& pair : dict) {
        if (!first) cout << ", ";
        cout << "{\"" << pair.first << "\", \"" << pair.second << "\"}";
        first = false;
    }
    cout << "}" << endl;
}

int main() {
    Codec codec;
    
    // Test Case 1: Normal case with special characters
    cout << "Test Case 1: Special characters in values" << endl;
    map<string, string> dict1 = {{"name", "John:Doe"}, {"city", "New,York"}};
    string encoded1 = codec.serialize(dict1);
    map<string, string> decoded1 = codec.deserialize(encoded1);
    cout << "Original: "; printMap(dict1);
    cout << "Decoded:  "; printMap(decoded1);
    assert(mapsEqual(dict1, decoded1));
    cout << "PASSED\n" << endl;
    
    // Test Case 2: Special characters in both keys and values
    cout << "Test Case 2: Special characters in keys and values" << endl;
    map<string, string> dict2 = {{"key:1", "val=ue"}, {"k\ney", "v"}};
    string encoded2 = codec.serialize(dict2);
    map<string, string> decoded2 = codec.deserialize(encoded2);
    cout << "Original: "; printMap(dict2);
    cout << "Decoded:  "; printMap(decoded2);
    assert(mapsEqual(dict2, decoded2));
    cout << "PASSED\n" << endl;
    
    // Test Case 3: Empty dictionary
    cout << "Test Case 3: Empty dictionary" << endl;
    map<string, string> dict3 = {};
    string encoded3 = codec.serialize(dict3);
    map<string, string> decoded3 = codec.deserialize(encoded3);
    cout << "Original: "; printMap(dict3);
    cout << "Decoded:  "; printMap(decoded3);
    assert(mapsEqual(dict3, decoded3));
    cout << "PASSED\n" << endl;
    
    // Test Case 4: Empty strings
    cout << "Test Case 4: Empty strings as keys/values" << endl;
    map<string, string> dict4 = {{"", ""}, {"a", ""}, {"", "b"}};
    string encoded4 = codec.serialize(dict4);
    map<string, string> decoded4 = codec.deserialize(encoded4);
    cout << "Original: "; printMap(dict4);
    cout << "Decoded:  "; printMap(decoded4);
    assert(mapsEqual(dict4, decoded4));
    cout << "PASSED\n" << endl;
    
    // Test Case 5: Complex strings with multiple special characters
    cout << "Test Case 5: Complex strings" << endl;
    map<string, string> dict5 = {
        {"url", "https://example.com?param=value&other=123"},
        {"json", "{\"name\":\"test\",\"value\":100}"},
        {"multi\nline", "line1\nline2\nline3"}
    };
    string encoded5 = codec.serialize(dict5);
    map<string, string> decoded5 = codec.deserialize(encoded5);
    cout << "Original: "; printMap(dict5);
    cout << "Decoded:  "; printMap(decoded5);
    assert(mapsEqual(dict5, decoded5));
    cout << "PASSED\n" << endl;
    
    // Test Case 6: Strings that look like encoded data
    cout << "Test Case 6: Strings that look like encoded format" << endl;
    map<string, string> dict6 = {
        {"4:test", "5:value"},
        {"10#", "3:abc"}
    };
    string encoded6 = codec.serialize(dict6);
    map<string, string> decoded6 = codec.deserialize(encoded6);
    cout << "Original: "; printMap(dict6);
    cout << "Decoded:  "; printMap(decoded6);
    assert(mapsEqual(dict6, decoded6));
    cout << "PASSED\n" << endl;
    
    cout << "\n=== All test cases passed! ===" << endl;
    
    return 0;
}