#include "appcommon/NativeStages.h"
#include "biocommon/paf/PAF.h"

#include <algorithm>
#include <cstddef>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <streambuf>

#ifdef _WIN32
#define TGS_API extern "C" __declspec(dllexport)
#else
#define TGS_API extern "C" __attribute__((visibility("default")))
#endif

namespace {
    template<class F>
    int Boundary(char *error, std::size_t capacity, F action) noexcept
    {
        const char *message = nullptr;
        try {
            if (error && capacity) error[0] = '\0';
            action();
            return 0;
        } catch (const std::exception &failure) {
            message = failure.what();
            if (error && capacity) {
                const auto size = std::min(capacity - 1, std::strlen(message));
                std::memcpy(error, message, size);
                error[size] = '\0';
            }
        } catch (...) {
            message = "unknown native exception";
            if (error && capacity) {
                const auto size = std::min(capacity - 1, std::strlen(message));
                std::memcpy(error, message, size);
                error[size] = '\0';
            }
        }
        return 1;
    }

    std::ofstream Output(const char *path)
    {
        std::ofstream stream(path, std::ios::binary);
        if (!stream) throw std::runtime_error(std::string("cannot open output: ") + path);
        return stream;
    }

    void Close(std::ofstream &stream, const char *path)
    {
        stream.close();
        if (!stream) throw std::runtime_error(std::string("failed to close output: ") + path);
    }

    using ReadBlock = int (*)(char *, int);

    class ReadBuffer : public std::streambuf {
        ReadBlock read;
        char block[64 * 1024];
    public:
        explicit ReadBuffer(ReadBlock callback) : read(callback) {}
    protected:
        int_type underflow() override
        {
            if (gptr() && gptr() < egptr()) return traits_type::to_int_type(*gptr());
            const int count = read(block, static_cast<int>(sizeof block));
            if (count < 0 || count > static_cast<int>(sizeof block))
                throw std::runtime_error("failed to receive a PAF block");
            if (!count) return traits_type::eof();
            setg(block, block, block + count);
            return traits_type::to_int_type(*gptr());
        }
    };
}

TGS_API int tgs_abi_version() noexcept { return 1; }

TGS_API int tgs_split(const char *source, const char *prefix, char *error, std::size_t capacity) noexcept
{
    return Boundary(error, capacity, [&] { BGIQD::NATIVE::SplitScaffolds(source, prefix); });
}

TGS_API int tgs_prepare_paf(const char *source, const char *output, char *error, std::size_t capacity) noexcept
{
    return Boundary(error, capacity, [&] {
        std::ifstream input(source, std::ios::binary);
        if (!input) throw std::runtime_error(std::string("cannot open PAF: ") + source);
        auto dest = Output(output);
        BGIQD::PAF::Prepare(input, dest);
        Close(dest, output);
    });
}

TGS_API int tgs_prepare_stream(ReadBlock read, const char *output, char *error, std::size_t capacity) noexcept
{
    return Boundary(error, capacity, [&] {
        ReadBuffer buffer(read);
        std::istream input(&buffer);
        auto dest = Output(output);
        BGIQD::PAF::Prepare(input, dest);
        Close(dest, output);
    });
}

TGS_API int tgs_select(const char *reads, const char *paf, const char *layout, const char *output,
                       int min_nread, int max_nread, int max_candidate, const char *log,
                       char *error, std::size_t capacity) noexcept
{
    return Boundary(error, capacity, [&] {
        auto diagnostics = Output(log);
        BGIQD::NATIVE::SelectCandidates(reads, paf, layout, output, min_nread, max_nread, max_candidate, &diagnostics);
        Close(diagnostics, log);
    });
}

TGS_API int tgs_fill(const char *reads, const char *paf, const char *assembly_prefix, const char *updated_layout,
                     int min_match, float min_idy, int gap_size_check, const char *log,
                     char *error, std::size_t capacity) noexcept
{
    return Boundary(error, capacity, [&] {
        auto diagnostics = Output(log);
        BGIQD::NATIVE::FillGapsTo(reads, paf, assembly_prefix, updated_layout, min_match, min_idy,
                                gap_size_check != 0, &diagnostics);
        Close(diagnostics, log);
    });
}

TGS_API int tgs_generate(const char *assembly_prefix, const char *updated_layout, const char *output_prefix,
                         const char *log, char *error, std::size_t capacity) noexcept
{
    return Boundary(error, capacity, [&] {
        auto diagnostics = Output(log);
        BGIQD::NATIVE::GenerateScaffoldsTo(assembly_prefix, updated_layout, output_prefix, &diagnostics);
        Close(diagnostics, log);
    });
}
