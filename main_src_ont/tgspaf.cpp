#include "biocommon/paf/PAF.h"
#include <exception>
#include <iostream>
#include <string>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

int main(int argc, char **argv)
{
    if (argc != 2 || std::string(argv[1]) != "prepare") {
        std::cerr << "Usage: tgspaf prepare < reads-as-query.paf > contigs-as-query.paf\n"
                     "Swap the query and target fields and retain the legacy contig-end filter.\n"
                     "Alignment tags are copied unchanged; this is not a full semantic inversion.\n";
        return 2;
    }
#ifdef _WIN32
    if (_setmode(_fileno(stdin), _O_BINARY) == -1 || _setmode(_fileno(stdout), _O_BINARY) == -1) {
        std::cerr << "tgspaf prepare: cannot set binary stream mode\n";
        return 1;
    }
#endif
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    try {
        BGIQD::PAF::Prepare(std::cin, std::cout);
    } catch (const std::exception &error) {
        std::cerr << "tgspaf prepare: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
