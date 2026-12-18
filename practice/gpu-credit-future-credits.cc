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
    multimap<long long, long long> active_credits; // sorted by expire_time(key), value is credits
    multimap<long long, pair<long long, long long>> future_credits; // sorted by add_time(key)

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
        if (add_time >= expire_time) {
            return false;
        }
        if (credits <= 0) {
            return false;
        }
        future_credits.emplace(add_time, make_pair(expire_time, credits));
        return true;
    }
    
    void print(string msg) {
        return;
        cout << msg << endl;
        cout << "Active credits: " << endl;
        for (auto it = active_credits.begin(); it != active_credits.end(); it++) {
            cout << "expire_time: " << it->first << ", credits: " << it->second << endl;
        }
        cout << "Future credits: " << endl;
        for (auto it = future_credits.begin(); it != future_credits.end(); it++) {
            cout << "add_time: " << it->first << ", expire_time: " << it->second.first << ", credits: " << it->second.second << endl;
        }
    }

    void cleanup(long long time) {
        // first move future credits that are active before time to active credits
        auto f = future_credits.begin();
        while (f != future_credits.end() && f->first <= time) {
            active_credits.emplace(f->second.first, f->second.second); // sorted by expire_time
            future_credits.erase(f);
            f = future_credits.begin();
        }
        // then evict all expired credits
        auto it = active_credits.begin();
        while (it != active_credits.end() && it->first <= time) {
            active_credits.erase(it);
            it = active_credits.begin();
        }
        print("after cleanup");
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
        cleanup(cost_time);
        if (active_credits.empty()) {
            return false;
        }
        // traverse all active credits to make sure there is enough balance        
        auto a = active_credits.begin();
        long long credit_sum = 0;
        bool has_enough = false;
        while (a != active_credits.end()) {
            credit_sum += a->second;
            if (credit_sum >= credits) {
                has_enough = true;
                break;
            }
            a++;
        }
        if (!has_enough) {
            return false;
        }
        // deduct crdits from active credits
        a = active_credits.begin();
        print("before deducting cost " + to_string(credits));
        long long needed = credits;
        while (needed > 0 && a != active_credits.end()) {
            if (a->second >= needed) {
                a->second -= needed;
                break;
            } else {
                needed -= a->second;
                active_credits.erase(a);
                a = active_credits.begin();
            }
        }
        print("after deducting cost before 1st removal " + to_string(credits));
        // if the 1st credit is 0, remove it
        if (active_credits.begin()->second == 0) {
            active_credits.erase(active_credits.begin());
        }
        print("after deducting cost " + to_string(credits));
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
        cleanup(query_time);
        // traverse both map and sum up
        long long credit_sum = 0;
        for (auto it = active_credits.begin(); it != active_credits.end(); it++) {
            credit_sum += it->second;
        }
        for (auto it = future_credits.begin(); it != future_credits.end(); it++) {
            credit_sum += it->second.second;
        }
        return credit_sum;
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
            assert_equals(manager.getBalance(10), 5, "Balance after add");
            assert_true(manager.cost(15, 3), "Basic cost operation");
            assert_equals(manager.getBalance(15), 2, "Balance after cost");
            assert_equals(manager.getBalance(20), 0, "Balance after expiration");
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 100, 50);
            assert_true(manager.cost(20, 30), "Cost less than balance");
            assert_equals(manager.getBalance(20), 70, "Remaining balance");
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 50, 30);
            assert_true(!manager.cost(15, 60), "Cost exceeds balance - should fail");
            assert_equals(manager.getBalance(15), 50, "Balance unchanged after failed cost");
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
            assert_equals(manager.getBalance(15), 0, "Zero balance after exact cost");
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 50, 20);
            assert_equals(manager.getBalance(25), 0, "Balance after expiration");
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
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 50, 30);
            manager.add(15, 30, 40);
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
            assert_equals(manager.getBalance(20), 25, "Complex FIFO - remaining");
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
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 50, 30);
            manager.cost(15, 20);   // 30 left
            manager.add(18, 40, 35); // 70 total
            manager.cost(22, 40);   // 30 left: 10 from first batch, 20 from second
            assert_equals(manager.getBalance(25), 30, "Complex interleaving");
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
            // At t=999, all 100 batches are activated (max add_time=990) and
            // none have expired (min expire_time=1000), so balance = 1000
            assert_equals(manager.getBalance(999), 1000, "Many additions");
            manager.cost(999, 500);
            assert_equals(manager.getBalance(999), 500, "Large cost from many batches");
        }
        
        {
            GPUCreditManager manager;
            manager.add(0, 1000000, 1000000);
            assert_true(manager.cost(500000, 999999), "Large numbers");
            assert_equals(manager.getBalance(500000), 1, "Large number remaining");
        }
    }
    
    void run_same_timestamp_operations() {
        cout << "\n========== SAME TIMESTAMP TESTS ==========\n";
        
        {
            GPUCreditManager manager;
            manager.add(10, 30, 40);
            manager.add(10, 20, 50);  // Same add time
            assert_equals(manager.getBalance(15), 50, "Multiple adds at same time");
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 50, 30);
            manager.add(15, 40, 30);  // Different add time, same expire time
            assert_equals(manager.getBalance(25), 90, "Same expiration time");
            assert_equals(manager.getBalance(35), 0, "After same expiration");
        }
    }
    
    void run_boundary_tests() {
        cout << "\n========== BOUNDARY TESTS ==========\n";
        
        {
            GPUCreditManager manager;
            manager.add(10, 50, 20);
            assert_equals(manager.getBalance(20), 0, "Balance at exact expiration time");
        }
        
        {
            GPUCreditManager manager;
            manager.add(10, 100, 30);
            manager.cost(10, 50);  // Cost at same time as add
            assert_equals(manager.getBalance(10), 50, "Cost at add time");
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