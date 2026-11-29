#pragma once

/**
 * @file
 * @brief Write-then-rename file output.
 *
 * Output goes to `<path>.tmp.<pid>` and is renamed over `<path>` only after a clean flush and close.
 * A full disk often surfaces only at that last flush, which is why success is judged after close().
 * If anything fails, the temp file is removed and `<path>` is left untouched.
 * As a result, in-place updates (-i X -o X) never truncate the input while it is still being read.
 * A device, FIFO or socket at `<path>` is written directly instead, because a rename would replace it.
 */

#include <cstdio>
#include <fstream>
#include <string>

#include <sys/stat.h>
#include <unistd.h>

namespace tpoptoa {

/// Runs @p write on a stream for the temp file, then renames it over @p path.
/// A false return leaves a regular file at @p path unchanged, while a device, FIFO or socket may already hold some bytes.
template <typename Writer>
bool atomic_write(const char* path, Writer&& write) {
    // stat() follows symlinks, so a link to a device or FIFO is written in place too.
    struct stat st;
    const bool special = ::stat(path, &st) == 0 && !S_ISREG(st.st_mode);
    const std::string dest = special ? std::string(path) : std::string(path) + ".tmp." + std::to_string(::getpid());
    bool written = false;

    {
        std::ofstream out(dest, std::ios::binary);

        if (out) {
            write(out);
            out.flush();
            written = static_cast<bool>(out);
            out.close();
            written = written && !out.fail();
        }
    }
    if (special) return written;
    if (written && std::rename(dest.c_str(), path) == 0) return true;

    std::remove(dest.c_str());
    return false;
}

}
