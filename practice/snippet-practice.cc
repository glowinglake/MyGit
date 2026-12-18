#include <iostream>
#include <vector>
#include <string>
#include <algorithm>
#include <functional>
#include <optional>
#include <map>

// --- MODULE 1: FUNCTIONAL OOD (Strategy Pattern) ---
// Task: Use std::function to create a flexible "Filter" system for Products.
struct Product {
    std::string name;
    int price;
    double rating;
};

class ProductCatalog {
    std::vector<Product> products;
public:
    ProductCatalog(std::vector<Product> p) : products(std::move(p)) {}

    // Practice using std::function as a predicate
    std::vector<Product> filter(std::function<bool(const Product&)> criteria) {
        std::vector<Product> results;        
        for (const auto& p : products) {
            if (criteria(p)) results.emplace_back(p);
        }
        return results;
    }
};

// --- MODULE 2: MODERN ERROR HANDLING (std::optional) ---
// Task: Implement a safe lookup that handles "Not Found" without magic numbers or exceptions.
class Database {
    std::map<int, std::string> users = {{1, "Alice"}, {2, "Bob"}, {3, "Charlie"}};
public:
    // Practice returning std::optional<T>
    std::optional<std::string> getUserById(int id) {
        if (users.count(id)) {
            return std::optional<std::string>(users[id]);
        }
        return std::nullopt; 
    }
};

// --- MODULE 3: COMPLEX CUSTOM SORTING ---
// Task: Sort Items based on multiple criteria: Primary (Priority DESC), Secondary (Name ASC).
struct Item {
    int priority;
    std::string name;
};

void solveCustomSort() {
    std::vector<Item> items = {{2, "Banana"}, {5, "Apple"}, {2, "Apple"}, {5, "Zebra"}};

    // Practice using a lambda for multi-level sorting
    std::function<bool(const Item& a, const Item& b)> f = [](const Item& a, const Item& b) {
        // TODO: If priorities are different, return a.priority > b.priority
        // TODO: If priorities are equal, return a.name < b.name
        if (a.priority == b.priority) return a.name < b.name;
        else return a.priority > b.priority;
    };
    std::sort(items.begin(), items.end(), f);

    for (const auto& item : items) {
        std::cout << item.priority << " " << item.name << std::endl;
    }
}

struct comp {
    bool operator()(int a, int b) const {
        return a > b;
    }
};

void compSort() {
    std::vector<int> v = {1, 2, 3, 4, 5};
    std::sort(v.begin(), v.end(), comp());
    std::map<int, int, comp> m = {{1, 2}, {2, 3}};

    std::cout<<m.begin()->first<<std::endl;
    std::cout<<m.begin()->second<<std::endl;
    std::cout<<m.rbegin()->first<<std::endl;
    std::cout<<m.rbegin()->second<<std::endl;

}

// --- TEST HARNESS ---
int main() {
    // Test 1: Functional Filter
    ProductCatalog catalog({{ "Laptop", 1000, 4.5 }, { "Mouse", 25, 3.8 }, { "Phone", 500, 4.2 }});
    auto cheapProducts = catalog.filter([](const Product& p) { 
        return p.price < 100; 
    });

    // Test 2: Optional Handling
    Database db;
    auto user = db.getUserById(2);
    if (user) {
        std::cout << "Found: " << *user << std::endl; // Accessing optional value
    } else {
        std::cout << "User not found." << std::endl;
    }

    // Test 3: Custom Sort verification
    solveCustomSort();
    compSort();

    std::cout << "All modules compiled and ran!" << std::endl;
    return 0;
}