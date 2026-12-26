// Prints app::version_line(PROGRAM, VERSION, REVISION) for apps/common/tests/test_version.py.
#include "../version.hpp"

int main(int argc, char** argv) {
    if (argc != 4) {
        return 2;
    }
    std::cout << mahoqc::app::version_line(argv[1], argv[2], argv[3]) << '\n';
    return 0;
}
