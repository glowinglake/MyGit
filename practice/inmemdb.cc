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
#include <set>


using namespace std;    

struct Row {
    map<string, string> fields;
}; 
struct Table {
    vector<string> schema; 
    vector<Row> rows;
    set<int> deletedRows;
    map<string, map<string, set<int>>> columnIndices; // "name" => {"john" => {0, 1}, "tom"=>{2}}
};

struct Where {
    string column;
    string op; // equal for now
    string value;
};

set<int> set_intersection(set<int>& s1, set<int>& s2) {
    set<int> result;
    for (auto s:s2) {
        if (s1.find(s) != s1.end()) {
            result.insert(s);
        }
    }
    return result;
}

set<int> intersection(vector<set<int>>& sets) {
    set<int> result = sets[0];
    for (int i = 1; i < sets.size(); i++) {
        result = set_intersection(result, sets[i]);
    }
    return result;
}

class InMemDB {
public:
    InMemDB() {
        
    }
    map<string, Table> tables;
    
    void createTable(string tableName, vector<string> schema, vector<string> primaryKeys) {
        Table table;
        table.schema = schema;
        for (auto & k: primaryKeys) {
            table.columnIndices[k] = map<string, set<int>>();
        }
        tables[tableName] = table;
    }

    void insertRow(string tableName, Row row) {
        // check schema match
        if (tables[tableName].schema.size() != row.fields.size()) {
            throw std::runtime_error("Schema mismatch");
        }
        tables[tableName].rows.push_back(row);
        int rowIndex = tables[tableName].rows.size() - 1;
        // update index
        for (auto& [c, idx]: tables[tableName].columnIndices) {
            // for each primary key
            idx[row.fields[c]].insert(rowIndex);
        }
    }

    void deleteRow(string tableName, const vector<Where>& wheres) {
        //tables[tableName].deletedRows.insert(rowIndex);
    }

    vector<Row> select(string tableName, const vector<Where>& wheres) {
        // check where clauses that uses primary keys
        auto& table = tables[tableName];
        vector<set<int>> columnToRows;
        for (auto& where: wheres) {
            if (table.columnIndices.find(where.column) != table.columnIndices.end()) {
                columnToRows.push_back(table.columnIndices[where.column][where.value]);
            }
        }
        // find intersect of all sets
        set<int> result = intersection(columnToRows);

        // now, go through each row to validate all where clauses matches
        set<int> finalResult;
        for (int r : result) {
            auto& row = table.rows[r];
            for (auto& where: wheres) {
                if (row.fields[where.column] != where.value) {
                    break;
                }
            }
            finalResult.insert(r);
        }
        
        vector<Row> finalRows;
        for (auto& f: finalResult) {
            finalRows.push_back(table.rows[f]);
        }
        return finalRows;
    }

};

void printRows(vector<Row>&& rows) {
    for (auto& row: rows) {
        for (auto& field: row.fields) {
            cout << field.first << ":" << field.second << " ";
        }
        cout << endl;
    }
}

int main() {
   InMemDB db;
   db.createTable("users", {"name", "age"}, {"name"});
   db.insertRow("users", {{{"name", "john"}, {"age", "30"}}});
   db.insertRow("users", {{{"name", "tom"}, {"age", "40"}}});
   db.insertRow("users", {{{"name", "jerry"}, {"age", "50"}}});
    db.deleteRow("users", {{"name", "john"}});
   printRows(db.select("users", {{"name", "=", "john"}}));
}
