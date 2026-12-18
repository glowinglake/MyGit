#include <iostream>
#include <vector>
#include <map>
#include <list>
#include <thread>
#include <mutex>
#include <chrono>
#include <string_view>
#include <algorithm>
#include <numeric>
#include <ranges>
#include <format>

using namespace std;    



class Sheet {
public:
    Sheet() {
        
    }
    map<string, int> values;
    map<string, vector<string>> sums;
    map<string, vector<string>> inverseDependencies; // A=B+C, {B:{A}, C:{A}}
    map<string, int> cache;

    bool checkDependency(string cell, string dep) {
        // traverse dep DAG and check that cell does not depend on dep
        if (cell == dep) {
            return true;
        }
        for (const auto& c : inverseDependencies[dep]) {
            if (checkDependency(cell, c)) {
                return true;
            }
        }
        return false;
    }

    void invalidateCache(string cell) {
        cache.erase(cell);
        for (const auto& c : inverseDependencies[cell]) {
            invalidateCache(c);
        }
    }

    void setCell(string cell, string val) {
        if (val.starts_with('=')) {

            vector<string> sum;
            string expr = val.substr(1);
            size_t pos = 0;
            while ((pos = expr.find('+')) != string::npos) {
                sum.push_back(expr.substr(0, pos));
                expr.erase(0, pos + 1);
            }
            if (!expr.empty()) sum.push_back(expr);
            for (const auto& c : sum) {
                if (checkDependency(c, cell)) {
                    throw std::runtime_error("Circular dependency detected");
                }
            }

            // invalidate dependencies
            inverseDependencies.erase(cell);
            for (const auto& c : sum) {
                inverseDependencies[c].push_back(cell);
            }
            sums[cell] = sum;
        } else {
            values[cell] = std::stoi(val);
        }
        invalidateCache(cell);
    }

    int getCell(string cell) {
        if (cache.find(cell) != cache.end()) {
            return cache[cell];
        }
        if (values.find(cell) != values.end()) {
            cache[cell] = values[cell];
            return values[cell];
        } else if (sums.find(cell) != sums.end()) {
            int sum = 0;
            for (const auto& c : sums[cell]) {
                sum += getCell(c);
            }
            cache[cell] = sum;
            return sum;
        } else {
            cache[cell] = 0;
            return 0;
        }
    }
};

int main() {
    Sheet sheet;
    sheet.setCell("A", "1");
    sheet.setCell("B", "=A");
    sheet.setCell("C", "=B");
    sheet.setCell("D", "=A+B+B+C+C+C");
    cout << sheet.getCell("D") << endl;
    sheet.setCell("A", "2");
    sheet.setCell("B", "1");
    cout << sheet.getCell("D") << endl;
    cout << sheet.getCell("D") << endl;
    cout << sheet.getCell("D") << endl;
}
