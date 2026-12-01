// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef SYSTEM_HH
#define SYSTEM_HH

#if defined(__clang__)
#include "spdlog/spdlog.h"
#elif defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wstringop-overflow"
#include "spdlog/spdlog.h"
#pragma GCC diagnostic pop
#endif

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wnull-dereference"
#include <regex>
#pragma GCC diagnostic pop
#include <string>
#include <vector>

#include <system_error>

#if __has_include(<filesystem>)
#include <filesystem>
namespace fs = std::filesystem;
#elif __has_include(<experimental/filesystem>)
#include <experimental/filesystem>
namespace fs = std::experimental::filesystem;
#else
#error "Could not find includes: <filesystem> or <experimental/filesystem>"
#endif

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wtautological-compare"
#include "fmt/ranges.h"
#pragma GCC diagnostic pop
#include "fmt/std.h"

namespace achilles {

class ProcessGroup;

namespace SystemVariables {
const std::regex &ValidPluginName();
}

class PathVariables {
  public:
    PathVariables() { InitializeStandalone(); }

    // Locates the install tree from wherever the Achilles libraries were loaded, so it can move
    void InitializeStandalone();

    void InitializePython(fs::path root, fs::path libs, fs::path data, fs::path flux) {
        rootPath = root;
        sharePath = root;
        libsPath = libs;
        dataPath = data;
        fluxPath = flux;
    }

    fs::path RootPath() const { return rootPath; }
    fs::path SharePath() const { return sharePath; }
    fs::path FluxPath() const { return fluxPath; }
    fs::path DataPath() const { return dataPath; }
    fs::path LibsPath() const { return libsPath; }
    fs::path CachePath() const { return cacheDefault; }

    static PathVariables &Instance();

  private:
    fs::path rootPath;
    fs::path libsPath;
    fs::path sharePath;
    fs::path fluxPath;
    fs::path dataPath;
    fs::path defaultsPath;
    const fs::path cacheDefault = ".achilles/cache";
};

namespace Filesystem {

std::vector<fs::path> AchillesPath();
std::string FindFile(const std::string &filename, const std::string &head);
std::string FindFlux(const std::string &filename, const std::string &head);

class Cache {
  public:
    Cache() = default;
    Cache(const fs::path &path) : m_path{path} {}
    Cache(const Cache &) = default;
    Cache(Cache &&) = default;
    Cache &operator=(const Cache &) = default;
    Cache &operator=(Cache &&) = default;
    ~Cache() = default;

    const fs::path &Path() const { return m_path; }
    fs::path &Path() { return m_path; }

    bool FindCachedState(std::size_t);
    template <typename T> bool SaveState(const T &object) {
        auto cachePath = Path() / fmt::format("{:x}", std::hash<T>{}(object));
        if(fs::exists(cachePath)) spdlog::debug("Cache: Overwriting existing cache for {}", object);
        fs::create_directories(cachePath);
        return object.Save(cachePath);
    }
    template <typename T> bool LoadState(T &object) {
        auto cachePath = Path() / fmt::format("{:x}", std::hash<T>{}(object));
        if(!fs::exists(cachePath)) {
            spdlog::debug("Cache: Not found for {}", object);
            return false;
        }
        fs::create_directories(cachePath);
        return object.Load(cachePath);
    }

  private:
    fs::path m_path{PathVariables::Instance().CachePath()};
};

enum class FileType { any = -1, regular, directory, empty };

std::vector<std::string> GetPluginPaths();

template <typename T> bool is_type(const T &path, FileType type) {
    switch(type) {
    case FileType::any:
        return true;
    case FileType::regular:
        return fs::is_regular_file(path);
    case FileType::directory:
        return fs::is_directory(path);
    case FileType::empty:
        return fs::is_empty(path);
    }
    return false;
}

template <typename Func>
void RecurseDirectories(const fs::path &directory, Func f, FileType type = FileType::any) {
    // Plugin/search directories are optional and may not exist.
    std::error_code ec;
    if(!fs::is_directory(directory, ec)) return;
    for(const auto &file_path : fs::recursive_directory_iterator(directory, ec)) {
        if(ec) break;
        if(!is_type(file_path, type)) continue;
        f(file_path);
    }
}

bool CreateDirectories(const fs::path &path);

} // namespace Filesystem

} // namespace achilles

#endif
