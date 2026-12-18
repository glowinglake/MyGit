#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <optional>
#include <cassert>
#include <filesystem>

// ==========================================
// 1. THE INTERFACE
// ==========================================
class IResumableIterator {
public:
    virtual ~IResumableIterator() = default;

    // Returns the next element, or std::nullopt if done.
    virtual std::optional<std::string> next() = 0;

    // Returns a serialized string representing current progress.
    virtual std::string get_state() = 0;

    // Restores progress from a serialized string.
    virtual void set_state(const std::string& state) = 0;
};

// ==========================================
// 2. YOUR IMPLEMENTATION
// ==========================================

// --- YOUR IMPLEMENTATION START ---

class ResumableListIterator : public IResumableIterator {
private:
    const std::vector<std::string>& data;
    // Add your internal state tracking variables here
    int index;

public:
    explicit ResumableListIterator(const std::vector<std::string>& input_data) 
        : data(input_data) {
        // Initialize
        index = 0;
    }

    std::optional<std::string> next() override {
        if (index < data.size()) {
            return data[index++];
        }
        return std::nullopt;
    }

    std::string get_state() override {
        return std::to_string(index);
    }

    void set_state(const std::string& state) override {
        index = std::stoi(state);
    }
};

class ResumableFileIterator : public IResumableIterator {
private:
    std::vector<std::string> file_paths;
    // Add internal state (e.g., current file index, line number, or file stream)
    int file_index;
    int line_index;
    std::ifstream file_stream;

public:
    explicit ResumableFileIterator(std::vector<std::string> paths) 
        : file_paths(std::move(paths)) {
        // Initialize
        file_index = 0;
        line_index = 0;
    }

    std::optional<std::string> next() override {
        // TODO: Implement
        // 1. Read line from current file.
        // 2. If EOF, move to next file.
        // 3. Skip empty files.
        if (file_index >= file_paths.size()) return std::nullopt;
        if (!file_stream.is_open()) {
            file_stream.open(file_paths[file_index]);
        }
        std::string line;
        if (std::getline(file_stream, line)) {
            line_index++;
            return line;
        } else {
            //EOF
            file_index++;
            line_index = 0;
            file_stream.close();
            return next();
        }
        return std::nullopt;
    }

    std::string get_state() override {
        // serialize file_index and line_index
        return std::to_string(file_index) + "," + std::to_string(line_index);
    }

    void set_state(const std::string& state) override {
        // Parse the string and restore file pointers
        int split = state.find(',');
        file_index = std::stoi(state.substr(0, split));
        line_index = std::stoi(state.substr(split + 1));

        // now set the file stream to file + line position
        file_stream.open(file_paths[file_index]);
        for (int i=0; i<line_index; i++) {
            std::string line;
            std::getline(file_stream, line);
        }
    }
};

// --- YOUR IMPLEMENTATION END ---


// ==========================================
// 3. TEST HARNESS (DO NOT MODIFY)
// ==========================================

void create_dummy_files() {
    std::ofstream("f1.txt") << "line1\nline2\nline3";
    std::ofstream("f2.txt") << ""; // Empty file
    std::ofstream("f3.txt") << "line4\nline5";
    std::ofstream("f4.txt") << "\nline6"; // Empty first line
}

void cleanup_dummy_files() {
    std::remove("f1.txt");
    std::remove("f2.txt");
    std::remove("f3.txt");
    std::remove("f4.txt");
}

void test_list_iterator() {
    std::cout << "[Test] List Iterator Basic..." << std::endl;
    std::vector<std::string> data = {"A", "B", "C", "D", "E"};
    ResumableListIterator iter(data);
    
    assert(iter.next() == "A");
    assert(iter.next() == "B");
    
    std::string state = iter.get_state();
    std::cout << "   State captured: " << state << std::endl;
    
    assert(iter.next() == "C");
    
    // Resume in a new instance
    ResumableListIterator iter2(data);
    iter2.set_state(state);
    
    assert(iter2.next() == "C");
    assert(iter2.next() == "D");
    assert(iter2.next() == "E");
    assert(iter2.next() == std::nullopt);
    
    std::cout << "   PASSED" << std::endl;
}

void test_empty_list_iterator() {
    std::vector<std::string> data = {};
    ResumableListIterator iter(data);
    assert(iter.next() == std::nullopt);
    assert(iter.get_state() == "0");
    std::cout << "   PASSED" << std::endl;
}

void test_empty_file_iterator() {
    std::vector<std::string> files = {};
    ResumableFileIterator iter(files);
    assert(iter.next() == std::nullopt);
    assert(iter.get_state() == "0,0");
    std::cout << "   PASSED" << std::endl;
}

void test_single_file_iterator() {
    std::cout << "[Test] Single File Iterator..." << std::endl;
    create_dummy_files();
    std::vector<std::string> files = {"f1.txt"};
    ResumableFileIterator iter(files);
    assert(iter.next() == "line1");
    assert(iter.next() == "line2");
    assert(iter.next() == "line3");
    std::string state = iter.get_state();
    std::cout << "   State captured: " << state << std::endl;
    ResumableFileIterator iter2(files);
    iter2.set_state(state);
    assert(iter2.next() == std::nullopt);
    std::cout << "   PASSED" << std::endl;
}

void test_file_iterator() {
    std::cout << "[Test] File Iterator (Multi-file + Empty file)..." << std::endl;
    create_dummy_files();
    
    std::vector<std::string> files = {"f1.txt", "f2.txt", "f3.txt", "f4.txt"};
    ResumableFileIterator iter(files);
    
    // f1.txt
    assert(iter.next() == "line1");
    assert(iter.next() == "line2");
    
    // Save state in middle of f1
    std::string state = iter.get_state();
    std::cout << "   State captured: " << state << std::endl;
    
    assert(iter.next() == "line3"); 
    
    // f2 is empty, should skip to f3
    assert(iter.next() == "line4"); 
    
    // RESUME CHECK
    std::cout << "   Resuming from state..." << std::endl;
    ResumableFileIterator iter2(files);
    iter2.set_state(state);
    
    // Should resume exactly after line2 (which is line3)
    assert(iter2.next() == "line3"); 
    assert(iter2.next() == "line4"); 
    assert(iter2.next() == "line5");
    
    // f4 has empty first line then line6
    std::optional<std::string> val = iter2.next();
    
    // Note: Behavior on empty lines depends on implementation (return "" or skip). 
    // Usually readline returns "" which is a valid string, not nullopt.
    // If your implementation skips empty lines, adjust expectation.
    // Here we assume standard readline behavior where "\n" -> empty string.
    bool isEmptyOrLine6 = (val == "" || val == "line6");
    assert(isEmptyOrLine6); 
    
    if(val == "") assert(iter2.next() == "line6");
    
    assert(iter2.next() == std::nullopt);
    
    cleanup_dummy_files();
    std::cout << "   PASSED" << std::endl;
}

int main() {
    try {
        test_list_iterator();
        test_empty_list_iterator();
        std::cout << "----------------" << std::endl;
        test_file_iterator();
        test_single_file_iterator();
        test_empty_file_iterator();
        std::cout << "----------------" << std::endl;
        std::cout << "ALL TESTS PASSED." << std::endl;
    } catch (const std::exception& e) {
        std::cerr << "Test Failed: " << e.what() << std::endl;
        cleanup_dummy_files();
        return 1;
    }
    return 0;
}