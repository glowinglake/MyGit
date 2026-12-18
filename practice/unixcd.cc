#include <iostream>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <exception>
#include <set>
#include <sstream>
#include <cassert>

using namespace std;

class Solution {
public:
    /**
     * @brief Resolves a path command from the current directory
     * 
     * @param currentPath The current working directory (absolute path)
     * @param command The cd command to execute (can be relative or absolute)
     * @param symlinks Map of symbolic links (path -> target)
     * @return string The resolved absolute path after executing the command
     * 
     * Time Complexity: O(n) where n is the total length of path components
     * Space Complexity: O(n) for storing path components and cycle detection
     */
    string resolvePath(string currentPath, string command, 
                       unordered_map<string, string>& symlinks) {
        // TODO: Implement your solution here
        while (command.size()>0 && command.back() == '/') {
            command.pop_back(); // /a/b/c or a/b/c
        }
        if (command.size() == 0) {
            return resolve(currentPath, symlinks);
        }
        if (command[0] == '/') { // no need to care about currentPath
            return resolve(command, symlinks);
        }
        // command is relative path a/b/c
        return resolve(currentPath + '/' + command, symlinks);        
    }
    
private:
    vector<string> split(string path) {
        // split by '/'
        vector<string> res;
        string cur;
        for (int i=0; i<path.size(); i++) {
            if (path[i] == '/') {
                if (cur.size() > 0) {
                    res.push_back(cur);
                    cur.clear();
                }
            } else {
                cur += path[i];
            }
        }
        if (cur.size() > 0) {
            res.push_back(cur);
        }
        return res;
    }
    string resolve(string path, unordered_map<string, string>& symlinks) {
        vector<string> paths = split(path);
        
        vector<string> staged;
        for (auto& p : paths) {
            if (p == ".") {
                continue;
            } else if (p == "..") {
                if (!staged.empty()) {
                    staged.pop_back();
                }
            } else if (p.empty()) {
                continue;
            } else {
                staged.push_back(p);
            }
        }
        string res;
        for (auto& p : staged) {
            res += "/" + p;
        }
        if (res.empty()) {
            return "/";
        }
        // now resolve symlinks
        set<string> visited;
        return reduceSymlinks(res, symlinks, visited); 
    }

    string reduceSymlinks(string& path, unordered_map<string, string>& symlinks, set<string>& visited) {
        if (visited.count(path)) {
            throw runtime_error("cycle in symlink");
        }
        visited.insert(path);
        // find the longest prefix match in symlinks
        int foundlength = 0;
        string foundkey;
        for (auto& [k,v]: symlinks) {
            if (path.starts_with(k) && (path.size() == k.size() || path[k.size()] == '/')) {
                if (foundlength == 0) {
                    foundlength = k.size();
                    foundkey = k;
                } else {
                    if (k.size() > foundlength) {
                        foundlength = k.size();
                        foundkey = k;
                    }
                }
            }
        }
        // if path doesn't match any symlink key, we have reduced it, return it
        if (foundlength == 0) {
            return path;
        } else {
            string reducedPath = symlinks[foundkey] + path.substr(foundlength);
            return reduceSymlinks(reducedPath, symlinks, visited);
        }
    }
        
    
};

// Test cases
void runTests() {
    Solution solution;
    unordered_map<string, string> symlinks;
    
    // Test Case 1: Basic relative path with .. and .
    cout << "Test 1: ";
    string result1 = solution.resolvePath("/foo/bar", "boo/./../doe", symlinks);
    cout<<" Test 1: "<<result1<<endl;
    assert(result1 == "/foo/bar/doe");
    cout << "PASSED (Expected: /foo/bar/doe, Got: " << result1 << ")" << endl;
    
    // Test Case 2: Absolute path
    cout << "Test 2: ";
    string result2 = solution.resolvePath("/foo/bar", "/usr/local", symlinks);
    assert(result2 == "/usr/local");
    cout << "PASSED (Expected: /usr/local, Got: " << result2 << ")" << endl;
    
    // Test Case 3: Going above root
    cout << "Test 3: ";
    string result3 = solution.resolvePath("/foo", "../../..", symlinks);
    assert(result3 == "/");
    cout << "PASSED (Expected: /, Got: " << result3 << ")" << endl;
    
    // Test Case 4: Multiple consecutive slashes
    cout << "Test 4: ";
    string result4 = solution.resolvePath("/foo//bar", "baz///qux", symlinks);
    assert(result4 == "/foo/bar/baz/qux");
    cout << "PASSED (Expected: /foo/bar/baz/qux, Got: " << result4 << ")" << endl;
    
    // Test Case 5: Current directory references
    cout << "Test 5: ";
    string result5 = solution.resolvePath("/foo/bar", "./././baz", symlinks);
    assert(result5 == "/foo/bar/baz");
    cout << "PASSED (Expected: /foo/bar/baz, Got: " << result5 << ")" << endl;
    
    // Test Case 6: Complex path with multiple .. 
    cout << "Test 6: ";
    string result6 = solution.resolvePath("/a/b/c/d", "../../e/./f/../g", symlinks);
    assert(result6 == "/a/b/e/g");
    cout << "PASSED (Expected: /a/b/e/g, Got: " << result6 << ")" << endl;
    
    // Test Case 7: Symbolic link (simple)
    cout << "Test 7: ";
    symlinks["/home/user/link"] = "/var/data";
    string result7 = solution.resolvePath("/home/user", "link/files", symlinks);
    cout<<result7<<endl;
    assert(result7 == "/var/data/files");

    // Test Case 7.1: Symbolic link (partial)
    cout << "Test 7.1: ";
    symlinks.clear();
    symlinks["/home/user/lin"] = "/var/data";
    string result71 = solution.resolvePath("/home/user", "link/files", symlinks);
    cout<<result71<<endl;
    assert(result71 == "/home/user/link/files");
    
    cout << "PASSED (Expected: /var/data/files, Got: " << result7 << ")" << endl;
    
    // Test Case 9: Symbolic link cycle detection
    cout << "Test 9: ";
    symlinks.clear();
    symlinks["/link1"] = "/link2";
    symlinks["/link2"] = "/link3";
    symlinks["/link3"] = "/link1";
    try {
        string result9 = solution.resolvePath("/", "link1", symlinks);
        cout << "FAILED (Should have detected cycle)" << endl;
    } catch (const runtime_error& e) {
        cout << "PASSED (Cycle detected: " << e.what() << ")" << endl;
    }
    
    // Test Case 10: Empty command (stay in current directory)
    cout << "Test 10: ";
    symlinks.clear();
    string result10 = solution.resolvePath("/foo/bar", "", symlinks);
    assert(result10 == "/foo/bar");
    cout << "PASSED (Expected: /foo/bar, Got: " << result10 << ")" << endl;
    
    // Test Case 11: Root directory
    cout << "Test 11: ";
    string result11 = solution.resolvePath("/", "foo/bar", symlinks);
    assert(result11 == "/foo/bar");
    cout << "PASSED (Expected: /foo/bar, Got: " << result11 << ")" << endl;
    
    // Test Case 12: Trailing slashes
    cout << "Test 12: ";
    string result12 = solution.resolvePath("/foo/bar/", "baz/", symlinks);
    assert(result12 == "/foo/bar/baz");
    cout << "PASSED (Expected: /foo/bar/baz, Got: " << result12 << ")" << endl;


    
    cout << "\n✅ All tests completed!" << endl;
}

int main() {
    runTests();
    return 0;
}
