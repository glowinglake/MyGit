#include <cstdlib>
#include <iostream>
#include <iterator>
#include <locale>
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
#include <list>
#include <functional>
#include <thread>
#include <chrono>
#include <condition_variable>

using namespace std;


class Crawler {

  vector<thread> threads;
  int numThreads;
  list<string> pendingUrls;
  unordered_set<string> visited;
  unordered_map<string, string> crawlResult; // url -> html
  mutex mu;
  condition_variable cv;
  int activeWorker;
  bool stopped;
  string sanitize(string url) {
    // remove trailing /, http/https, remove suffix params 
    return url;
  }
  vector<string> fetch(string url) {
    this_thread::sleep_for(std::chrono::seconds(1));
    cout<< "crawl for "<<url<<endl;
    return {"a", "b/c", "d"};
  }
  void crawlUrl() {
      while (1) {
      string url;
      {
        unique_lock<mutex> lock(mu);        
        if (pendingUrls.empty()) {
          cv.wait(lock, [&] { return stopped || !pendingUrls.empty() || activeWorker == 0;});
        }
        if (stopped || (pendingUrls.empty() && activeWorker == 0))
          return;
        url = pendingUrls.front();

        pendingUrls.pop_front();
        if (visited.count(url)) {
          continue;
        }
        visited.insert(url);
        activeWorker++;  
      }      
      
      // blocking, can take time
      vector<string> urls = fetch(url);
      {
        lock_guard<mutex> lock(mu);      
        
        for (auto& s : urls) {
          string sanitizedUrl = sanitize(s);
          if (visited.count(sanitizedUrl) == 0) {
            pendingUrls.push_back(sanitizedUrl);
          }
        }
        activeWorker--;
        cv.notify_all();
        
      }
    }
  }
  public:
  Crawler(int t) : numThreads(t), stopped(false), activeWorker(0) {
    if (numThreads <= 0) {
      throw runtime_error("wrong num threads");
    }
  };
  void start(const string& url) {
    pendingUrls.push_back(url);
    for (int i=0; i<numThreads; i++) {
      thread t(&Crawler::crawlUrl, this);
      threads.emplace_back(move(t));
    }
    // wait for all threads to exit
    for (int i=0; i<numThreads; i++) {
      threads[i].join();
    }
  }
  void stop() {
    lock_guard<mutex> lock(mu);
    
    stopped = true;
    cv.notify_all();
  }
};

int main() {
    const std::string startURL = "https://example.com";
    const int maxThreads = 4;

    Crawler crawler(maxThreads);
    crawler.start(startURL);
    cout<<"done";
    return 0;
}