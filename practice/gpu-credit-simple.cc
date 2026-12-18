/**
 * OpenAI Staff SWE Interview Question: GPU Credit Manager
 * 
 * Problem Statement:
 * Implement a GPU credit management system that tracks credits with expiration times.
 * The system must handle three types of operations in chronological order:
 * 
 * 1. Add(time_t, credits, expire_time_t): Add credits at time_t that expire at expire_time_t
 * 2. Cost(time_t, credits): Deduct credits at time_t if sufficient balance exists
 * 3. GetBalance(time_t): Query current balance at time_t (optional extension)
 * 
 * Key Requirements:
 * - Maintain chronological ordering of all events
 * - Cost operation uses FIFO (First In First Out) - consume oldest credits first
 * - When deducting credits, adjust future expiration events accordingly
 * - Return false from Cost() if insufficient balance at that timestamp
 * - All timestamps must be monotonically increasing per operation type
 * 
 * Example:
 *   Add(10, 5, 20)   // At t=10, add 5 credits expiring at t=20
 *   Cost(15, 3)      // At t=15, consume 3 credits → Success
 *   // After Cost, the expire event at t=20 should be updated from 5 to 2
 * 
 * Complexity Requirements:
 * - Add: O(log n) or better
 * - Cost: O(k) where k = number of expiration events to adjust
 * - Space: O(n) where n = number of pending expiration events
 * 
 * Follow-up Questions to Consider:
 * 1. How would you handle concurrent operations? (thread safety)
 * 2. What if we need to support credit refunds?
 * 3. How to optimize for read-heavy workloads (many balance queries)?
 * 4. How to persist state for recovery after crashes?
 * 5. How to handle very large numbers of pending expirations efficiently?
 */

#include <iostream>
#include <vector>
#include <map>
#include <queue>
#include <deque>
#include <algorithm>
#include <cassert>
#include <sstream>
#include <iomanip>

using namespace std;

/**
 * GPUCreditManager
 * 
 * Implementation Notes:
 * - Uses a sorted map (or multimap) to track future expiration events
 * - Each expiration event maps: expire_time -> amount_to_expire
 * - When Cost() is called, we iterate through pending expirations in FIFO order
 *   and deduct from them until the cost is satisfied
 * 
 * Alternative Approaches:
 * 1. Event-based simulation: Store all events and replay them
 * 2. Segment tree: For range queries and updates
 * 3. Priority queue: For efficient expiration lookup
 */
class GPUCreditManager {
private:
    // TODO: Add your data structures here
    // Suggestions:
    // - Map to track expiration events: map<timestamp, amount>
    // - Variable to track current balance
    // - Consider using multimap if multiple expirations can occur at same time

    // credits sorted by expire time (ascending). second pair is credits
    vector<pair<long long, long long>> credits_;
public:
    GPUCreditManager() {
        // TODO: Initialize your data structures
    }
    
    /**
     * Add credits at a specific timestamp with an expiration time
     * 
     * @param add_time: Timestamp when credits are added
     * @param credits: Number of credits to add (must be > 0)
     * @param expire_time: Timestamp when these credits expire (must be > add_time)
     * @return: true if operation successful, false otherwise
     * 
     * Time Complexity: O(log n) where n is number of expiration events
     */
    bool add(long long add_time, long long credits, long long expire_time) {
        if (add_time >= expire_time || credits <= 0) {
            return false;
        }
        credits_.push_back(make_pair(expire_time, credits));
        sort(credits_.begin(), credits_.end());
        return true;
    }
    
    /**
     * Deduct credits at a specific timestamp
     * 
     * @param cost_time: Timestamp when credits are consumed
     * @param credits: Number of credits to deduct (must be > 0)
     * @return: true if sufficient balance exists and operation successful, false otherwise
     * 
     * Algorithm:
     * 1. Check if current balance >= credits (consider expired credits)
     * 2. If insufficient, return false
     * 3. Deduct credits from pending expirations in FIFO order (oldest first)
     * 4. Update or remove expiration events as needed
     * 
     * Time Complexity: O(k) where k is number of expiration events affected
     */
    bool cost(long long cost_time, long long credits) {
        // evict all elements that's expired
        while (!credits_.empty() && credits_.front().first <= cost_time) {
            credits_.erase(credits_.begin());
        }
        long long balance = 0;
        for (auto& credit : credits_) {
            balance += credit.second;
            if (balance >= credits) {
                break;
            }
        }
        if (balance < credits) {
            return false;
        }
        // we have enough balance, deduct them
        int i;
        for (i=0 ; i<credits_.size(); i++) {
            if (credits_[i].second > credits) {
                credits_[i].second -= credits;
                break; // delete all entries before i
            } else {                
                credits -= credits_[i].second;
                credits_[i].second = 0;
            }
        }
        // delete all entries before i-th (i entries in total)
        credits_.erase(credits_.begin(), credits_.begin() + i);
        return true;
    }
    
    /**
     * Get current balance at a specific timestamp
     * 
     * @param query_time: Timestamp to query balance
     * @return: Current balance after accounting for expirations up to query_time
     * 
     * Time Complexity: O(log n)
     */
    long long getBalance(long long query_time) {
        // evict all elements that's expired
        while (!credits_.empty() && credits_.front().first <= query_time) {
            credits_.erase(credits_.begin());
        }
        long long balance = 0;
        for (auto& credit : credits_) {
            balance += credit.second;
        }
        return balance;
    }
    
    /**
     * Debug method to print current state
     */
    void printState() const {
        // TODO: Implement for debugging
        cout << "Current state of GPU Credit Manager:\n";
        // Print pending expirations, current balance, etc.
    }
};

// ============================================================================
// TEST CASES
// ============================================================================

class TestRunner {
private:
    int passed = 0;
    int failed = 0;
    
    void assert_true(bool condition, const string& test_name) {
        if (condition) {
            cout << "✓ PASS: " << test_name << "\n";
            passed++;
        } else {
            cout << "✗ FAIL: " << test_name << "\n";
            failed++;
        }
    }
    
    void assert_equals(long long actual, long long expected, const string& test_name) {
        if (actual == expected) {
            cout << "✓ PASS: " << test_name << "\n";
            passed++;
        } else {
            cout << "✗ FAIL: " << test_name 
                 << " (expected: " << expected << ", got: " << actual << ")\n";
            failed++;
        }
    }
    
public:
    void run_basic_tests() {
        cout << "\n========== BASIC TESTS ==========\n";
        
        {
            GPUCreditManager manager;
            assert_true(manager.add(10, 5, 20), "Basic add operation");
            assert_equals(manager.getBalance(11), 5, "Balance after add");
            assert_true(manager.cost(15, 3), "Basic cost operation");
            assert_equals(manager.getBalance(16), 2, "Balance after cost");
            assert_equals(manager.getBalance(21), 0, "Balance after expiration");
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 100, 50);
            assert_true(manager.cost(20, 30), "Cost less than balance");
            assert_equals(manager.getBalance(21), 70, "Remaining balance");
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 50, 30);
            assert_true(!manager.cost(15, 60), "Cost exceeds balance - should fail");
            assert_equals(manager.getBalance(16), 50, "Balance unchanged after failed cost");
        }
    }
    
    void run_edge_cases() {
        cout << "\n========== EDGE CASES ==========\n";
        
        {
            GPUCreditManager manager;
            assert_equals(manager.getBalance(0), 0, "Empty manager balance");
            assert_true(!manager.cost(10, 1), "Cost with no credits");
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 100, 20);
            assert_true(manager.cost(15, 100), "Cost exact balance");
            assert_equals(manager.getBalance(16), 0, "Zero balance after exact cost");
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 50, 20);
            assert_equals(manager.getBalance(25), 0, "Balance after expiration");
        }
        
        {
            GPUCreditManager manager;
            assert_equals(manager.getBalance(5), 0, "Balance before any operations");
            manager.add(10, 100, 50);
            assert_equals(manager.getBalance(11), 100, "Balance after add time");
        }
    }
    
    void run_multiple_additions() {
        cout << "\n========== MULTIPLE ADDITIONS ==========\n";
        
        {
            GPUCreditManager manager;
            manager.add(10, 50, 30);
            manager.add(15, 30, 40);
            manager.add(20, 20, 50);
            assert_equals(manager.getBalance(25), 100, "Multiple additions - total balance");
            assert_equals(manager.getBalance(35), 50, "Balance after first expiration");
            assert_equals(manager.getBalance(45), 20, "Balance after second expiration");
            assert_equals(manager.getBalance(55), 0, "Balance after all expirations");
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 50, 30);
            manager.add(15, 30, 40);
            assert_equals(manager.getBalance(20), 80, "Total balance before expirations");
            assert_equals(manager.getBalance(35), 30, "Balance after first expiration");
            assert_equals(manager.getBalance(45), 0, "Balance after all expirations");
        }
    }
    
    void run_fifo_consumption() {
        cout << "\n========== FIFO CONSUMPTION TESTS ==========\n";
        
        {
            GPUCreditManager manager;
            manager.add(10, 50, 30);   // 50 credits expire at 30
            manager.add(15, 40, 40);   // 40 credits expire at 40
            manager.cost(20, 60);      // Should consume all 50 from first, then 10 from second
            assert_equals(manager.getBalance(25), 30, "Remaining after FIFO consumption");
            assert_equals(manager.getBalance(35), 30, "After first batch expires");
            assert_equals(manager.getBalance(45), 0, "After all expire");
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 30, 25);
            manager.add(12, 40, 35);
            manager.add(14, 30, 45);
            manager.cost(20, 75);  // Consume 30 + 40 + 5
            assert_equals(manager.getBalance(21), 25, "Complex FIFO - remaining");
            assert_equals(manager.getBalance(30), 25, "After first expiration");
            assert_equals(manager.getBalance(40), 25, "After second expiration");
            assert_equals(manager.getBalance(50), 0, "After all expirations");
        }
    }
    
    void run_interleaved_operations() {
        cout << "\n========== INTERLEAVED OPERATIONS ==========\n";
        
        {
            GPUCreditManager manager;
            manager.add(10, 100, 50);
            manager.cost(15, 20);
            manager.add(20, 50, 60);
            manager.cost(25, 30);
            assert_equals(manager.getBalance(30), 100, "Interleaved add/cost");
            assert_equals(manager.getBalance(55), 50, "After first expiration");
            assert_equals(manager.getBalance(65), 0, "After all expirations");
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 50, 30);
            manager.cost(15, 20);   // 30 left
            manager.add(18, 40, 35); // 70 total
            manager.cost(22, 40);   // 30 left: 10 from first batch, 20 from second
            assert_equals(manager.getBalance(25), 30, "Complex interleaving");
            assert_equals(manager.getBalance(32), 20, "After first batch expires (10 remaining from first consumed)");
            assert_equals(manager.getBalance(37), 0, "After second batch expires");
        }
    }
    
    void run_stress_tests() {
        cout << "\n========== STRESS TESTS ==========\n";
        
        {
            GPUCreditManager manager;
            // Add many small credits with wide expiration window
            for (int i = 0; i < 100; i++) {
                manager.add(i * 10, 10, i * 10 + 1000);
            }
            // Last add at t=990, earliest expire at t=1000
            // At t=995: all 100 batches active, none expired → balance = 1000
            assert_equals(manager.getBalance(995), 1000, "Many additions");
            manager.cost(996, 500);
            assert_equals(manager.getBalance(997), 500, "Large cost from many batches");
            assert_equals(manager.getBalance(2000), 0, "After all expirations");
        }
        
        {
            GPUCreditManager manager;
            manager.add(0, 1000000, 1000000);
            assert_true(manager.cost(500000, 999999), "Large numbers");
            assert_equals(manager.getBalance(500001), 1, "Large number remaining");
            assert_equals(manager.getBalance(1000001), 0, "After expiration");
        }
    }
    
    void run_same_timestamp_operations() {
        cout << "\n========== SAME TIMESTAMP TESTS ==========\n";
        
        {
            GPUCreditManager manager;
            manager.add(10, 30, 40);
            manager.add(11, 20, 50);  // Close add times, different expiration
            assert_equals(manager.getBalance(15), 50, "Multiple adds at close times");
            assert_equals(manager.getBalance(45), 20, "After first expiration");
            assert_equals(manager.getBalance(55), 0, "After second expiration");
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 50, 30);
            manager.add(15, 40, 30);  // Different add time, same expire time
            assert_equals(manager.getBalance(20), 90, "Before expiration");
            assert_equals(manager.getBalance(25), 90, "Same expiration time");
            assert_equals(manager.getBalance(35), 0, "After same expiration");
        }
    }
    
    void run_boundary_tests() {
        cout << "\n========== BOUNDARY TESTS ==========\n";
        
        {
            GPUCreditManager manager;
            manager.add(10, 50, 20);
            assert_equals(manager.getBalance(19), 50, "Balance just before expiration");
            assert_equals(manager.getBalance(20), 0, "Balance at exact expiration time");
            assert_equals(manager.getBalance(21), 0, "Balance just after expiration");
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 100, 30);
            manager.cost(11, 50);  // Cost right after add
            assert_equals(manager.getBalance(12), 50, "Cost right after add time");
            assert_equals(manager.getBalance(15), 50, "Balance after cost");
            assert_equals(manager.getBalance(35), 0, "After expiration");
        }
    }
    
    void print_summary() {
        cout << "\n========== TEST SUMMARY ==========\n";
        cout << "Passed: " << passed << "\n";
        cout << "Failed: " << failed << "\n";
        cout << "Total:  " << (passed + failed) << "\n";
        
        if (failed == 0) {
            cout << "\n🎉 All tests passed!\n";
        } else {
            cout << "\n⚠️  Some tests failed. Review implementation.\n";
        }
    }
};

// ============================================================================
// MAIN
// ============================================================================

int main() {
    cout << "========================================\n";
    cout << "OpenAI GPU Credit Manager - Staff SWE Interview\n";
    cout << "========================================\n";
    
    TestRunner runner;
    
    // Run all test suites
    runner.run_basic_tests();
    runner.run_edge_cases();
    runner.run_multiple_additions();
    runner.run_fifo_consumption();
    runner.run_interleaved_operations();
    runner.run_same_timestamp_operations();
    runner.run_boundary_tests();
    runner.run_stress_tests();
    
    // Print final summary
    runner.print_summary();
    
    cout << "\n========================================\n";
    cout << "Interview Tips for Staff Level:\n";
    cout << "========================================\n";
    cout << "1. Discuss time/space complexity of your solution\n";
    cout << "2. Consider thread-safety implications\n";
    cout << "3. Think about persistence and recovery\n";
    cout << "4. Optimize for the common case (what operations are most frequent?)\n";
    cout << "5. Discuss alternative data structures (heap, segment tree, etc.)\n";
    cout << "6. Consider memory optimization for millions of expiration events\n";
    cout << "7. How would you handle clock skew in distributed systems?\n";
    cout << "8. What monitoring/metrics would you add?\n";
    
    return 0;
}