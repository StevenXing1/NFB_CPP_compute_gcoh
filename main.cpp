#include <fstream>
#include <iostream>

int main() {
    std::cout << "Type 0 or 1 + Enter to pause or play …\n";
    char ch;
    while (std::cin >> ch) {
        if (ch != '0' && ch != '1') {
            std::cout << "  (ignored: type only 0 or 1)\n";
            continue;
        }
        std::ofstream f("control.txt", std::ios::trunc);
        f << ch << '\n';        // overwrite with the latest state
        f.flush();
        std::cout << "  wrote " << ch << " → control.txt\n";
    }
    return 0;
}