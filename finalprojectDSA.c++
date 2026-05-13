#include <iostream>
#include <string>
#include <vector>
#include <chrono>
#include <iomanip>
#include <algorithm>
#include <sstream>
#include <ctime>
#include <cassert>
#include <stdexcept>

// ============================================================
//  CONSTANTS
// ============================================================
static const int   TABLE_SIZE = 1009;      // prime → fewer collisions
static const int   RK_BASE    = 31;
static const long long RK_MOD = 1000000009LL;

// ============================================================
//  UTILITY: Input Validation
// ============================================================
static bool isValidDNA(const std::string& seq) {
    if (seq.empty()) return false;
    for (char c : seq) {
        char u = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        if (u != 'A' && u != 'T' && u != 'G' && u != 'C') return false;
    }
    return true;
}

static std::string currentTimestamp() {
    auto now = std::chrono::system_clock::now();
    std::time_t t = std::chrono::system_clock::to_time_t(now);
    std::string s = std::ctime(&t);
    if (!s.empty() && s.back() == '\n') s.pop_back();
    return s;
}

// ============================================================
//  NODE: DNARecord
// ============================================================
struct DNARecord {
    std::string specimenID;
    std::string speciesName;
    std::string dnaSequence;
    std::string dateAdded;
    DNARecord*  next;

    DNARecord(const std::string& id,
              const std::string& name,
              const std::string& seq,
              const std::string& date)
        : specimenID(id), speciesName(name),
          dnaSequence(seq), dateAdded(date), next(nullptr) {}

    // Non-copyable (prevent accidental shallow copies of linked nodes)
    DNARecord(const DNARecord&)            = delete;
    DNARecord& operator=(const DNARecord&) = delete;
};

// ============================================================
//  DATA STRUCTURE 1: Singly Linked List — Discovery Log
//  Invariants:
//    - head == nullptr  ↔  list is empty
//    - tail->next == nullptr always
//    - append() is O(1) via tail pointer
//    - destructor walks chain and deletes every node (no leaks)
// ============================================================
class DiscoveryLog {
private:
    DNARecord* head;
    DNARecord* tail;
    int        count;

public:
    DiscoveryLog() : head(nullptr), tail(nullptr), count(0) {}

    // --- Rule of Three ---
    // Destructor: frees every node
    ~DiscoveryLog() {
        DNARecord* cur = head;
        while (cur) {
            DNARecord* tmp = cur->next;
            delete cur;
            cur = tmp;
        }
        head = tail = nullptr;
    }

    // No copying — prevents double-free on the same node chain
    DiscoveryLog(const DiscoveryLog&)            = delete;
    DiscoveryLog& operator=(const DiscoveryLog&) = delete;

    // O(1) append
    void append(const std::string& id,
                const std::string& name,
                const std::string& seq,
                const std::string& date) {
        DNARecord* node = new DNARecord(id, name, seq, date);
        if (!tail) {
            head = tail = node;
        } else {
            tail->next = node;
            tail       = node;
        }
        ++count;
    }

    int size() const { return count; }
    bool empty() const { return count == 0; }

    // O(n) display
    void display() const {
        if (!head) {
            std::cout << "  [Discovery Log is empty]\n";
            return;
        }
        DNARecord* cur = head;
        int i = 1;
        while (cur) {
            std::cout << "  " << std::setw(3) << i++ << ". ["
                      << cur->specimenID << "]  "
                      << std::left << std::setw(28) << cur->speciesName
                      << "  Len: " << std::right << std::setw(6)
                      << cur->dnaSequence.size()
                      << " bp   Date: " << cur->dateAdded << "\n";
            cur = cur->next;
        }
    }

    // Snapshot of all pointers — used by Rabin-Karp scan
    std::vector<const DNARecord*> toVector() const {
        std::vector<const DNARecord*> v;
        v.reserve(static_cast<std::size_t>(count));
        DNARecord* cur = head;
        while (cur) { v.push_back(cur); cur = cur->next; }
        return v;
    }
};

// ============================================================
//  DATA STRUCTURE 2: Custom Hash Table (Separate Chaining)
//  Invariants:
//    - TABLE_SIZE is prime to minimize clustering
//    - Each bucket[i] is a singly-linked chain of DNARecord nodes
//    - insert() is O(1) amortized; exact search is O(1) amortized
//    - Destructor walks every bucket chain and deletes all nodes
// ============================================================
class HashTable {
private:
    DNARecord* buckets[TABLE_SIZE];
    int        totalEntries;
    int        collisionCount;

    // Polynomial rolling hash (position-weighted)
    int hashFunction(const std::string& seq) const {
        long long h = 0, p = 1;
        for (char c : seq) {
            h = (h + (static_cast<long long>(std::toupper(
                           static_cast<unsigned char>(c))) - 'A' + 1) * p)
                % TABLE_SIZE;
            p = (p * RK_BASE) % TABLE_SIZE;
        }
        return static_cast<int>(h);
    }

public:
    HashTable() : totalEntries(0), collisionCount(0) {
        for (int i = 0; i < TABLE_SIZE; ++i) buckets[i] = nullptr;
    }

    // --- Rule of Three ---
    // Destructor: free every node in every bucket chain
    ~HashTable() {
        for (int i = 0; i < TABLE_SIZE; ++i) {
            DNARecord* cur = buckets[i];
            while (cur) {
                DNARecord* tmp = cur->next;
                delete cur;
                cur = tmp;
            }
            buckets[i] = nullptr;
        }
    }

    HashTable(const HashTable&)            = delete;
    HashTable& operator=(const HashTable&) = delete;

    // Returns true if inserted, false if duplicate
    bool insert(const std::string& id,
                const std::string& name,
                const std::string& seq,
                const std::string& date) {
        if (!isValidDNA(seq)) return false;   // reject non-ACGT

        int idx = hashFunction(seq);
        DNARecord* cur = buckets[idx];
        while (cur) {
            if (cur->dnaSequence == seq) return false; // exact duplicate
            cur = cur->next;
        }
        if (buckets[idx]) ++collisionCount;

        DNARecord* node = new DNARecord(id, name, seq, date);
        node->next      = buckets[idx];   // prepend (O(1))
        buckets[idx]    = node;
        ++totalEntries;
        return true;
    }

    bool exactSearch(const std::string& seq) const {
        if (!isValidDNA(seq)) return false;
        int idx = hashFunction(seq);
        DNARecord* cur = buckets[idx];
        while (cur) {
            if (cur->dnaSequence == seq) return true;
            cur = cur->next;
        }
        return false;
    }

    int entries()    const { return totalEntries;  }
    int collisions() const { return collisionCount; }
    bool empty()     const { return totalEntries == 0; }
};

// ============================================================
//  ALGORITHM: Rabin-Karp String Matching
//  Average: O(n + m)  |  Worst: O(n * m)  |  Space: O(1)
// ============================================================
bool rabinKarp(const std::string& text, const std::string& pattern) {
    int n = static_cast<int>(text.size());
    int m = static_cast<int>(pattern.size());
    if (m == 0 || m > n) return false;

    long long ph = 0, th = 0, power = 1;

    for (int i = 0; i < m - 1; ++i)
        power = (power * RK_BASE) % RK_MOD;

    for (int i = 0; i < m; ++i) {
        ph = (ph * RK_BASE + pattern[i]) % RK_MOD;
        th = (th * RK_BASE + text[i])    % RK_MOD;
    }

    for (int i = 0; i <= n - m; ++i) {
        if (ph == th) {
            // Confirm character-by-character (eliminates spurious hits)
            bool match = true;
            for (int j = 0; j < m; ++j) {
                if (text[i + j] != pattern[j]) { match = false; break; }
            }
            if (match) return true;
        }
        if (i < n - m) {
            th = (RK_BASE * (th - text[i] * power) + text[i + m]) % RK_MOD;
            if (th < 0) th += RK_MOD;
        }
    }
    return false;
}

// ============================================================
//  BENCHMARKING UTILITY
// ============================================================
static void runBenchmark(const HashTable& db, const DiscoveryLog& log) {
    using namespace std::chrono;

    // --- Benchmark: Hash Table exact search ---
    const std::string testSeq = "ATGCGTACGA";
    const int ITERATIONS = 100000;

    auto t1 = high_resolution_clock::now();
    volatile bool found = false;
    for (int i = 0; i < ITERATIONS; ++i)
        found = db.exactSearch(testSeq);
    auto t2 = high_resolution_clock::now();

    double hashAvgUs = duration_cast<nanoseconds>(t2 - t1).count()
                       / static_cast<double>(ITERATIONS) / 1000.0;

    // --- Benchmark: Rabin-Karp pattern search ---
    const std::string pattern = "ACGA";
    auto records = log.toVector();

    auto t3 = high_resolution_clock::now();
    volatile bool rkFound = false;
    for (int i = 0; i < ITERATIONS; ++i)
        for (const auto* r : records)
            rkFound = rabinKarp(r->dnaSequence, pattern);
    auto t4 = high_resolution_clock::now();

    double rkAvgUs = duration_cast<nanoseconds>(t4 - t3).count()
                     / static_cast<double>(ITERATIONS) / 1000.0;

    std::cout << "\n===== PERFORMANCE PROFILING (" << ITERATIONS << " iterations) =====\n";
    std::cout << std::fixed << std::setprecision(4);
    std::cout << "  Hash Table Exact Search     : " << hashAvgUs << " µs/op  (avg O(1))\n";
    std::cout << "  Rabin-Karp Pattern Search   : " << rkAvgUs   << " µs/op  (avg O(n+m))\n";
    std::cout << "  Total entries in DB         : " << db.entries() << "\n";
    std::cout << "  Collision count             : " << db.collisions() << "\n";
    std::cout << "====================================================\n";
    (void)found; (void)rkFound;
}

// ============================================================
//  UNIT TESTS (lightweight, no external framework required)
//  Run with menu option 6. All assertions throw on failure.
// ============================================================
static void runUnitTests() {
    std::cout << "\n===== UNIT TESTS =====\n";
    int passed = 0, failed = 0;

    auto CHECK = [&](bool cond, const std::string& name) {
        if (cond) {
            std::cout << "  [PASS] " << name << "\n";
            ++passed;
        } else {
            std::cout << "  [FAIL] " << name << "\n";
            ++failed;
        }
    };

    // --- DiscoveryLog tests ---
    {
        DiscoveryLog dl;
        CHECK(dl.empty(),  "DiscoveryLog: empty on init");
        CHECK(dl.size() == 0, "DiscoveryLog: size=0 on init");

        dl.append("T001", "Test Species", "ATGC", "2026-01-01");
        CHECK(!dl.empty(),  "DiscoveryLog: not empty after append");
        CHECK(dl.size() == 1, "DiscoveryLog: size=1 after one append");

        dl.append("T002", "Second Species", "GCTA", "2026-01-02");
        CHECK(dl.size() == 2, "DiscoveryLog: size=2 after two appends");

        auto v = dl.toVector();
        CHECK(v.size() == 2, "DiscoveryLog: toVector returns 2 elements");
        CHECK(v[0]->specimenID == "T001", "DiscoveryLog: first element preserved in order");
        CHECK(v[1]->specimenID == "T002", "DiscoveryLog: second element preserved in order");
    }

    // --- HashTable tests ---
    {
        HashTable ht;
        CHECK(ht.empty(), "HashTable: empty on init");

        bool ins1 = ht.insert("T001", "Sp A", "ATGC", "2026-01-01");
        CHECK(ins1, "HashTable: first insert succeeds");
        CHECK(!ht.empty(), "HashTable: not empty after insert");
        CHECK(ht.entries() == 1, "HashTable: entries=1");

        // Duplicate detection
        bool ins2 = ht.insert("T002", "Sp B", "ATGC", "2026-01-01");
        CHECK(!ins2, "HashTable: duplicate sequence rejected");
        CHECK(ht.entries() == 1, "HashTable: entries still 1 after duplicate");

        // Exact search
        CHECK(ht.exactSearch("ATGC"), "HashTable: exactSearch finds existing sequence");
        CHECK(!ht.exactSearch("TTTT"), "HashTable: exactSearch returns false for missing");

        // Invalid DNA
        bool insInv = ht.insert("T003", "Sp C", "ATGX", "2026-01-01");
        CHECK(!insInv, "HashTable: invalid ACGT input rejected");

        // Empty table search
        HashTable empty;
        CHECK(!empty.exactSearch("ATGC"), "HashTable: search on empty table returns false");
    }

    // --- isValidDNA tests ---
    {
        CHECK(isValidDNA("ATGC"),    "isValidDNA: valid sequence passes");
        CHECK(isValidDNA("atgc"),    "isValidDNA: lowercase valid passes");
        CHECK(!isValidDNA("ATGX"),   "isValidDNA: invalid char rejected");
        CHECK(!isValidDNA(""),       "isValidDNA: empty string rejected");
        CHECK(isValidDNA("AAAAAAA"), "isValidDNA: repeated valid char passes");
    }

    // --- Rabin-Karp tests ---
    {
        CHECK(rabinKarp("ATGCGTACGA", "CGT"),  "RK: pattern found mid-sequence");
        CHECK(rabinKarp("ATGCGTACGA", "ATG"),  "RK: pattern found at start");
        CHECK(rabinKarp("ATGCGTACGA", "CGA"),  "RK: pattern found at end");
        CHECK(!rabinKarp("ATGCGTACGA", "TTT"), "RK: absent pattern not found");
        CHECK(!rabinKarp("AT", "ATGC"),        "RK: pattern longer than text");
        CHECK(!rabinKarp("ATGC", ""),           "RK: empty pattern returns false");
        CHECK(rabinKarp("AAAA", "AA"),          "RK: overlapping pattern found");
    }

    std::cout << "----------------------\n";
    std::cout << "  Results: " << passed << " passed, " << failed << " failed\n";
    std::cout << "======================\n";
}

// ============================================================
//  MAIN PROGRAM
// ============================================================
int main() {
    HashTable    db;
    DiscoveryLog log;

    // Preload Mt. Isarog biodiversity data
    struct SampleEntry { const char* id; const char* name; const char* seq; };
    SampleEntry samples[] = {
        {"S001", "Isarog Shrew Mouse",    "ATGCGTACGA"},
        {"S002", "Philippine Forest Frog","CGTACGTTAG"},
        {"S003", "Mt. Isarog Fern",       "TTGACCGTAA"},
        {"S004", "Luzon Tree Beetle",     "AACCGTAGCT"},
        {"S005", "Bicol Wild Orchid",     "GGCTAACCGT"}
    };
    std::string preloadDate = "2026-05-12";
    for (auto& s : samples)
        if (db.insert(s.id, s.name, s.seq, preloadDate))
            log.append(s.id, s.name, s.seq, preloadDate);

    int choice = 0;
    do {
        std::cout << "\n=== BIOSEQ — Mt. Isarog DNA Cataloging System ===\n";
        std::cout << " 1. Add new specimen\n";
        std::cout << " 2. View discovery log\n";
        std::cout << " 3. Exact DNA search (O(1) avg)\n";
        std::cout << " 4. Pattern search — Rabin-Karp (O(n+m) avg)\n";
        std::cout << " 5. Run performance benchmark\n";
        std::cout << " 6. Run unit tests\n";
        std::cout << " 7. Exit\n";
        std::cout << "Enter choice: ";

        if (!(std::cin >> choice)) {
            std::cin.clear();
            std::cin.ignore(1000, '\n');
            continue;
        }

        if (choice == 1) {
            std::string id, name, seq;
            std::cout << "Specimen ID   : "; std::cin >> id;
            std::cout << "Species Name  : "; std::cin.ignore(); std::getline(std::cin, name);
            std::cout << "DNA Sequence  : "; std::cin >> seq;

            if (!isValidDNA(seq)) {
                std::cout << "[ERROR] Sequence contains non-ACGT characters. Rejected.\n";
            } else if (db.insert(id, name, seq, currentTimestamp())) {
                log.append(id, name, seq, currentTimestamp());
                std::cout << "[OK] Specimen added successfully.\n";
            } else {
                std::cout << "[WARN] Duplicate DNA sequence detected. Not added.\n";
            }
        }
        else if (choice == 2) {
            std::cout << "\n--- Discovery Log (" << log.size() << " specimens) ---\n";
            log.display();
        }
        else if (choice == 3) {
            std::string seq;
            std::cout << "Enter DNA sequence to search: "; std::cin >> seq;
            if (!isValidDNA(seq)) {
                std::cout << "[ERROR] Invalid characters in sequence.\n";
            } else if (db.exactSearch(seq)) {
                std::cout << "[FOUND] DNA sequence is in the database.\n";
            } else {
                std::cout << "[NOT FOUND] DNA sequence is not in the database.\n";
            }
        }
        else if (choice == 4) {
            std::string pattern;
            std::cout << "Enter DNA pattern to search across all records: "; std::cin >> pattern;
            if (!isValidDNA(pattern)) {
                std::cout << "[ERROR] Invalid characters in pattern.\n";
            } else {
                bool found = false;
                for (const auto* rec : log.toVector()) {
                    if (rabinKarp(rec->dnaSequence, pattern)) {
                        std::cout << "  [MATCH] Pattern found in: "
                                  << rec->speciesName
                                  << " [" << rec->specimenID << "]\n";
                        found = true;
                    }
                }
                if (!found) std::cout << "  No genetic overlap found.\n";
            }
        }
        else if (choice == 5) {
            runBenchmark(db, log);
        }
        else if (choice == 6) {
            runUnitTests();
        }
        else if (choice != 7) {
            std::cout << "Invalid choice. Please enter 1-7.\n";
        }

    } while (choice != 7);

    std::cout << "\nExiting BioSeq. Goodbye!\n";
    // HashTable and DiscoveryLog destructors run here — zero leaks.
    return 0;
}