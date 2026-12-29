// For a test program that is a driver with failing I/O: the n-th call of write, close or rename by
// the side-car writer fails if MAHOQC_TEST_FAULT is <call>:<n>. The linker redirects the three
// calls (--wrap=write, --wrap=close, --wrap=rename). Included once, after the main program.
#pragma once

#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <string>

#include <unistd.h>

namespace {
bool fails(const char* call) {
    static const std::string fault = [] {
        const char* value = std::getenv("MAHOQC_TEST_FAULT");
        return std::string(value ? value : "");
    }();
    static int calls = 0;
    const auto colon = fault.find(':');
    return colon != std::string::npos && fault.compare(0, colon, call) == 0 &&
           ++calls == std::stoi(fault.substr(colon + 1));
}
int written = -1; // the last file that was written; other files are only read
} // namespace

extern "C" {
ssize_t __real_write(int, const void*, size_t);
int __real_close(int);
int __real_rename(const char*, const char*);
ssize_t __wrap_write(int file, const void* bytes, size_t count) {
    written = file;
    if (fails("write")) {
        errno = ENOSPC;
        return -1;
    }
    return __real_write(file, bytes, count);
}
int __wrap_close(int file) {
    const int status = __real_close(file);
    if (file == written && fails("close")) {
        errno = EIO;
        return -1;
    }
    return status;
}
int __wrap_rename(const char* from, const char* to) {
    if (fails("rename")) {
        errno = EACCES;
        return -1;
    }
    return __real_rename(from, to);
}
}
