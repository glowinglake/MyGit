#include <iostream>
#include <vector>
#include <map>
#include <list>
#include <thread>
#include <mutex>
#include <chrono>

using namespace std;    



struct Job {
    int id;
    int user_id;
    int cost;
    int priority;
    int submit_time;
};

struct Node {
    int id;
    int total_capacity;
    int used_capacity;
    list<Job*> jobs;
};

class Scheduler {
    public:
    map<int, int> user_credit;
    list<Job> pending_jobs;
    list<Node> nodes;
    mutex mtx;
public:
    void submit_job(Job& job) {
        lock_guard<mutex> lock(mtx);        
        pending_jobs.push_back(job);
    }
    void replenishCredit(int credit_per_user) {
        lock_guard<mutex> lock(mtx);
        for (auto& u : user_credit) {
            u.second += credit_per_user;
        }
    }
    void fetchNodeStates() {
        // periodically ask each nodes for their actual jobs and capacity
        // update scheduler's node states
    }

    Node* findNode(Job& job) {
        for (auto& node : nodes) {
            if (node.used_capacity + job.cost <= node.total_capacity) {
                return &node;
            }
        }
        return nullptr;
    }
    
    bool dispatchJob(Node* node, Job& job) {
        // talk to remote nodes to assign job
        return true;
    }
    
    void processOneJob() {
        lock_guard<mutex> lock(mtx);
        auto front = pending_jobs.front();
        
        if (user_credit[front.user_id] < front.cost) {
            // not enough credit
            pending_jobs.pop_front();
            pending_jobs.push_back(front);
            return;
        }
        // find suitable node to run this job 
        Node* node = findNode(front);
        if (node == nullptr) {
            pending_jobs.pop_front();
            pending_jobs.push_back(front);
            return;
        }
        if(dispatchJob(node, front)) {
            user_credit[front.user_id] -= front.cost;
            pending_jobs.pop_front();
            node->jobs.push_back(&front);
            node->used_capacity += front.cost;
        } else {
            pending_jobs.pop_front();
            pending_jobs.push_back(front);
        }

    }

    void stats() {
        lock_guard<mutex> lock(mtx);
        cout << "Pending jobs: " << pending_jobs.size() << endl;
        for (auto& u : user_credit) {
            cout << "User " << u.first << " has " << u.second << " credits" << endl;
        }
        for (auto& node : nodes) {
            cout << "Node " << node.id << " has " << node.used_capacity << " used capacity" << endl;
        }
    }

    void run() {
        thread t1(&Scheduler::processJobs, this);
        thread t2(&Scheduler::replenishCredits, this);
        t1.join();
        t2.join();
    }

    void jobSimulation() {
        while(true) {
            Job job;
            job.cost = rand() % 5;
            job.user_id = rand() % 5;
            submit_job(job);
            this_thread::sleep_for(chrono::milliseconds(10));

        }
    }

    void processJobs() {
        while(true) {
            processOneJob();
            this_thread::sleep_for(chrono::milliseconds(100));
        }
    }

    void replenishCredits() {
        while(true) {
            replenishCredit(10);
            stats();
            this_thread::sleep_for(chrono::milliseconds(5000));
        }
    }
};

int main() {
    Scheduler scheduler;
    scheduler.user_credit[0] = 0;
    scheduler.user_credit[1] = 10;
    scheduler.nodes.push_back(Node{0, 4, 0});
    scheduler.nodes.push_back(Node{1, 6, 0});
    thread t1(&Scheduler::jobSimulation, &scheduler);
    scheduler.run();
    return 0;
}
