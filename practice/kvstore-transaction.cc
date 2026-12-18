#include <iostream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <stack>
#include <optional>
#include <cassert>

using namespace std;

/**
 * PROBLEM STATEMENT:
 * Implement an in-memory key-value store with transaction support.
 * 
 * The store should support:
 * 1. Basic operations: set, get, delete
 * 2. Transaction operations: begin, commit, rollback
 * 3. Nested transactions (transactions within transactions)
 * 
 * RULES:
 * - Operations outside transactions are auto-committed
 * - BEGIN starts a new transaction
 * - COMMIT applies all changes from ALL open transactions to the main store
 * - ROLLBACK only rolls back the most recent transaction
 * - Nested transactions inherit state from parent
 * - Child transaction changes affect parent on commit
 */

class TransactionalKVStore {
private:
    // Main committed data store
    unordered_map<string, string> mainStore;

    
    // TODO: Design your transaction management structure here
    // Hint: You'll need to track:
    // 1. A stack of transactions
    // 2. Each transaction's changes (set/delete operations)
    
    // Example structure (you can modify):
    struct Transaction {
        unordered_map<string, string> changes;  // Key -> Value mappings in this transaction
        unordered_set<string> deletions;        // Keys deleted in this transaction
        // Add more fields as needed
    };
    
    // Transaction stack for nested transactions
    vector<Transaction> transactions;
    

    
public:
    TransactionalKVStore() {}
    
    /**
     * SET key value
     * Sets the key to hold the string value.
     * If key already exists, overwrites the value.
     */
    void set(const string& key, const string& value) {
        // TODO: Implement
        // Consider:
        // - Is there an active transaction?
        // - If yes, store in transaction's changes
        // - If no, update mainStore directly
        if (transactions.empty()) {
            mainStore[key] = value;
        } else {
            transactions.back().changes[key] = value;
            transactions.back().deletions.erase(key);
        }
    }
    
    /**
     * GET key
     * Returns the value associated with key, or empty optional if not found.
     */
    optional<string> get(const string& key) {        
        // find the topmost transcation that contains key or deletes key
        for (int i=transactions.size()-1; i>=0; i--) {
            if (transactions[i].changes.count(key)) return transactions[i].changes[key];
            if (transactions[i].deletions.count(key)) return nullopt;
        }
        // if not found, return mainStore result
        if (mainStore.count(key)) return mainStore[key];
        return nullopt;
    }
    
    /**
     * DELETE key
     * Removes the key from the store.
     */
    void remove(const string& key) {
        if (transactions.empty()) {
            mainStore.erase(key);
        } else {
            // just mark it as deleted in the topmost transaction
            transactions.back().deletions.insert(key);
            transactions.back().changes.erase(key);
        }
    }
    

    
    /**
     * BEGIN
     * Starts a new transaction.
     */
    void begin() {
        transactions.push_back(Transaction());
    }
    
    /**
     * COMMIT
     * Applies all changes from ALL open transactions to the main store.
     * Closes all transaction blocks.
     */
    void commit() {
        if (transactions.empty()) return;
        // apply all changes from top transaction to the next transaction
        // if there is only one transaction, its changes are committed to mainstore
        if (transactions.size() == 1) {
            for (auto& change : transactions[0].changes) {
                mainStore[change.first] = change.second;
            }
            for (auto& del : transactions[0].deletions) {
                mainStore.erase(del);
            }
            transactions.pop_back();
        } else {
            // multiple transactions, only close the top one
            int size = transactions.size();
            for (auto& change: transactions[size-1].changes) {
                transactions[size-2].changes[change.first] = change.second;
                transactions[size-2].deletions.erase(change.first);
            }
            for (auto& del: transactions[size-1].deletions) {
                transactions[size-2].deletions.insert(del);
                transactions[size-2].changes.erase(del);
            }
            transactions.pop_back();
        }
        
    }
    
    /**
     * ROLLBACK
     * Discards the most recent transaction block.
     * Does nothing if no transaction is active.
     */
    void rollback() {
        if (transactions.empty()) return;
        transactions.pop_back();
    }
};

// =============================================================================
// TEST CASES
// =============================================================================

void test1_BasicSetGet() {
    cout << "\n=== Test 1: Basic Set/Get ===\n";
    TransactionalKVStore store;
    
    store.set("a", "10");
    auto val = store.get("a");
    assert(val.has_value() && val.value() == "10");
    cout << "✓ Basic set/get works\n";
}

void test2_TransactionCommit() {
    cout << "\n=== Test 2: Transaction Commit ===\n";
    TransactionalKVStore store;
    
    store.set("a", "10");
    store.begin();
    store.set("a", "20");
    auto val = store.get("a");
    assert(val.has_value() && val.value() == "20");
    
    store.commit();
    val = store.get("a");
    assert(val.has_value() && val.value() == "20");
    cout << "✓ Transaction commit works\n";
}

void test3_TransactionRollback() {
    cout << "\n=== Test 3: Transaction Rollback ===\n";
    TransactionalKVStore store;
    
    store.set("a", "10");
    store.begin();
    store.set("a", "20");
    auto val = store.get("a");
    assert(val.has_value() && val.value() == "20");
    
    store.rollback();
    val = store.get("a");
    assert(val.has_value() && val.value() == "10");
    cout << "✓ Transaction rollback works\n";
}

void test4_NestedTransactions() {
    cout << "\n=== Test 4: Nested Transactions ===\n";
    TransactionalKVStore store;
    
    store.set("a", "10");
    store.begin();
    store.set("a", "20");
    store.begin();
    store.set("a", "30");
    
    auto val = store.get("a");
    assert(val.has_value() && val.value() == "30");
    
    store.rollback();  // Rollback inner transaction
    val = store.get("a");
    assert(val.has_value() && val.value() == "20");
    
    store.commit();  // Commit outer transaction
    val = store.get("a");
    assert(val.has_value() && val.value() == "20");
    cout << "✓ Nested transactions work\n";
}

void test5_DeleteOperation() {
    cout << "\n=== Test 5: Delete Operation ===\n";
    TransactionalKVStore store;
    
    store.set("a", "10");
    auto val = store.get("a");
    assert(val.has_value() && val.value() == "10");
    
    store.remove("a");
    val = store.get("a");
    assert(!val.has_value());
    cout << "✓ Delete operation works\n";
}

void test6_DeleteInTransaction() {
    cout << "\n=== Test 6: Delete in Transaction ===\n";
    TransactionalKVStore store;
    
    store.set("a", "10");
    store.begin();
    store.remove("a");
    auto val = store.get("a");
    assert(!val.has_value());
    
    store.rollback();
    val = store.get("a");
    assert(val.has_value() && val.value() == "10");
    cout << "✓ Delete in transaction with rollback works\n";
}



void test7_ComplexScenario() {
    cout << "\n=== Test 9: Complex Scenario ===\n";
    TransactionalKVStore store;
    
    store.set("a", "10");
    store.set("b", "20");
    store.begin();
    store.set("a", "30");
    store.set("c", "30");
    store.begin();
    store.set("b", "40");
    store.remove("a");
    
    assert(!store.get("a").has_value());
    assert(store.get("b").value() == "40");
    assert(store.get("c").value() == "30");
    
    store.rollback();  // Rollback inner transaction
    assert(store.get("a").value() == "30");
    assert(store.get("b").value() == "20");
    
    store.commit();  // Commit outer transaction
    assert(store.get("a").value() == "30");
    assert(store.get("c").value() == "30");
    cout << "✓ Complex scenario works\n";
}

void test8_MultipleRollbacks() {
    cout << "\n=== Test 10: Multiple Rollbacks ===\n";
    TransactionalKVStore store;
    
    store.set("x", "50");
    store.begin();
    store.set("x", "60");
    store.rollback();
    store.rollback();  // Should do nothing (no active transaction)
    
    auto val = store.get("x");
    assert(val.has_value() && val.value() == "50");
    cout << "✓ Multiple rollbacks handled correctly\n";
}

int main() {
    cout << "========================================\n";
    cout << "Transactional KV Store Test Suite\n";
    cout << "========================================\n";
    
    try {
        test1_BasicSetGet();
        test2_TransactionCommit();
        test3_TransactionRollback();
        test4_NestedTransactions();
        test5_DeleteOperation();
        test6_DeleteInTransaction();
        test7_ComplexScenario();
        test8_MultipleRollbacks();
        
        cout << "\n========================================\n";
        cout << "✓ All tests passed!\n";
        cout << "========================================\n";
    } catch (const exception& e) {
        cout << "\n✗ Test failed: " << e.what() << "\n";
        return 1;
    }
    
    return 0;
}