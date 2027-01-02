/***********************************************************************
/
/  MULTI-TIER HARDWARE TOPOLOGY, CGROUP/MPS MEMORY CEILINGS, &
/  CONTENDED TIERED ALPHA-BETA COMMUNICATION MODEL (LoadBalancing = 5)
/
************************************************************************/

#include "lb/EnzoTopology.h"

#ifdef USE_MPI
#include <mpi.h>
#endif

#if defined(__linux__)
#include <dlfcn.h>
#include <sched.h>
#include <unistd.h>
#endif

#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <mutex>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoMpiTags.h"
#include "EnzoTarget.h"
#include "mpi/EnzoMpi.h"

double ReturnWallTime(void);

namespace enzo::topo {

namespace {

// Removes leading and trailing ASCII whitespace from nullable C string `s`.
// Returns an empty string when `s` is null.
std::string trim_ascii(const char *s) {
  if (s == nullptr) {
    return {};
  }
  const char *b = s;
  while (*b != '\0' && std::isspace(static_cast<unsigned char>(*b))) {
    ++b;
  }
  const char *e = b + std::strlen(b);
  while (e > b && std::isspace(static_cast<unsigned char>(*(e - 1)))) {
    --e;
  }
  return std::string(b, static_cast<std::size_t>(e - b));
}

// Returns true iff `tok` is non-empty and every byte is an ASCII decimal digit.
// Casts to unsigned char before calling std::isdigit to avoid UB on negative chars.
bool is_all_digits(const std::string &tok) noexcept {
  if (tok.empty()) {
    return false;
  }
  for (char c : tok) {
    if (!std::isdigit(static_cast<unsigned char>(c))) {
      return false;
    }
  }
  return true;
}

// Splits `s` on single delimiter `sep`, keeping empty tokens for consecutive
// or trailing separators so fixed-position address fields preserve their indices.
std::vector<std::string> split_char(const std::string &s, char sep) {
  std::vector<std::string> out;
  std::size_t start = 0;
  while (start <= s.size()) {
    const std::size_t pos = s.find(sep, start);
    if (pos == std::string::npos) {
      out.push_back(s.substr(start));
      break;
    }
    out.push_back(s.substr(start, pos - start));
    start = pos + 1;
  }
  return out;
}

// Reads up to 511 bytes from the first line of `path` (e.g., procfs or sysfs)
// and stores the ASCII-trimmed text in `out`. Returns false if `path` is null,
// unreadable, empty, or contains only whitespace.
bool read_first_line_file(const char *path, std::string &out) {
  out.clear();
  if (path == nullptr) {
    return false;
  }
  FILE *fp = std::fopen(path, "r");
  if (fp == nullptr) {
    return false;
  }
  char buf[512];
  const bool ok = (std::fgets(buf, sizeof(buf), fp) != nullptr);
  std::fclose(fp);
  if (!ok) {
    return false;
  }
  out = trim_ascii(buf);
  return !out.empty();
}

// Parses `MemTotal:` (reported in KiB) from /proc/meminfo and converts it to bytes.
// Returns 0 on non-Linux hosts or if /proc/meminfo cannot be opened or parsed.
std::uint64_t query_proc_meminfo_bytes() noexcept {
#if defined(__linux__)
  FILE *fp = std::fopen("/proc/meminfo", "r");
  if (fp == nullptr) {
    return 0;
  }
  char line[256];
  std::uint64_t kb = 0;
  while (std::fgets(line, sizeof(line), fp) != nullptr) {
    if (std::strncmp(line, "MemTotal:", 9) == 0) {
      char *end = nullptr;
      const auto v = static_cast<std::uint64_t>(std::strtoull(line + 9, &end, 10));
      if (end != line + 9) {
        kb = v;
      }
      break;
    }
  }
  std::fclose(fp);
  return kb * static_cast<std::uint64_t>(1024);
#else
  return 0;
#endif
}

// Parses a single-line cgroup memory-limit file and returns the limit in bytes.
// Treats "max", zero, invalid text, and kernel sentinels >= 1 EiB as unbounded (0).
std::uint64_t parse_cgroup_byte_file(const char *path) noexcept {
  std::string txt;
  if (!read_first_line_file(path, txt)) {
    return 0;
  }
  if (txt == "max") {
    return 0;
  }
  char *end = nullptr;
  const auto val = static_cast<std::uint64_t>(std::strtoull(txt.c_str(), &end, 10));
  if (end == txt.c_str() || val == 0u) {
    return 0;
  }
  // Ignore kernel page-max sentinels (>= 1 EiB).
  constexpr std::uint64_t kOneExbibyte = static_cast<std::uint64_t>(1u) << 60u;
  if (val >= kOneExbibyte) {
    return 0;
  }
  return val;
}

// Queries the unified cgroup v2 hierarchy ("0::/..." in /proc/self/cgroup) and walks
// upward to /sys/fs/cgroup/memory.max to find the tightest ancestor memory limit.
// Returns the minimum finite limit in bytes, or 0 if unbounded or non-Linux.
std::uint64_t query_cgroup_v2_memory_max_bytes() noexcept {
#if defined(__linux__)
  std::uint64_t best = 0;
  auto update_min = [&](std::uint64_t v) {
    if (v > 0 && (best == 0 || v < best)) {
      best = v;
    }
  };

  FILE *fp = std::fopen("/proc/self/cgroup", "r");
  if (fp != nullptr) {
    char line[512];
    while (std::fgets(line, sizeof(line), fp) != nullptr) {
      // cgroup v2 unified hierarchy line: "0::/..."
      if (std::strncmp(line, "0::", 3) == 0) {
        const std::string rel = trim_ascii(line + 3);
        if (!rel.empty() && rel[0] == '/') {
          // Walk from leaf cgroup up to /sys/fs/cgroup to catch ancestor slice limits.
          std::string cur = rel;
          while (!cur.empty()) {
            const std::string p = "/sys/fs/cgroup" + cur + "/memory.max";
            update_min(parse_cgroup_byte_file(p.c_str()));
            if (cur == "/") {
              break;
            }
            const std::size_t slash = cur.find_last_of('/');
            cur = (slash == 0 || slash == std::string::npos) ? std::string("/")
                                                             : cur.substr(0, slash);
          }
        }
      }
    }
    std::fclose(fp);
  }
  update_min(parse_cgroup_byte_file("/sys/fs/cgroup/memory.max"));
  return best;
#else
  return 0;
#endif
}

// Queries the cgroup v1 memory controller path listed in /proc/self/cgroup plus the
// root /sys/fs/cgroup/memory/memory.limit_in_bytes cap.
// Returns the minimum finite limit in bytes, or 0 if unbounded or non-Linux.
std::uint64_t query_cgroup_v1_memory_limit_bytes() noexcept {
#if defined(__linux__)
  std::uint64_t best = 0;
  auto update_min = [&](std::uint64_t v) {
    if (v > 0 && (best == 0 || v < best)) {
      best = v;
    }
  };

  FILE *fp = std::fopen("/proc/self/cgroup", "r");
  if (fp != nullptr) {
    char line[512];
    while (std::fgets(line, sizeof(line), fp) != nullptr) {
      const char *c1 = std::strchr(line, ':');
      if (c1 == nullptr) {
        continue;
      }
      const char *c2 = std::strchr(c1 + 1, ':');
      if (c2 == nullptr) {
        continue;
      }
      const std::string subsys(c1 + 1, static_cast<std::size_t>(c2 - (c1 + 1)));
      if (subsys.find("memory") != std::string::npos) {
        const std::string rel = trim_ascii(c2 + 1);
        if (!rel.empty() && rel[0] == '/') {
          const std::string p = "/sys/fs/cgroup/memory" + rel + "/memory.limit_in_bytes";
          update_min(parse_cgroup_byte_file(p.c_str()));
        }
      }
    }
    std::fclose(fp);
  }
  update_min(parse_cgroup_byte_file("/sys/fs/cgroup/memory/memory.limit_in_bytes"));
  return best;
#else
  return 0;
#endif
}

// Parses an unsigned base-10 integer environment variable named `name`.
// Returns 0 if the variable is unset, empty, or does not start with a digit.
std::uint64_t parse_env_u64(const char *name) noexcept {
  const char *v = std::getenv(name);
  if (v == nullptr || v[0] == '\0') {
    return 0;
  }
  char *end = nullptr;
  const auto parsed = static_cast<std::uint64_t>(std::strtoull(v, &end, 10));
  if (end == v) {
    return 0;
  }
  return parsed;
}

// Derives the Slurm per-node RAM budget in bytes from SLURM_MEM_PER_NODE,
// SLURM_MEM_PER_CPU, or SLURM_MEM_PER_GPU (all specified in MiB). Falls back to
// `node_size` (local MPI rank count) when node CPU or GPU count env vars are unset.
std::uint64_t query_slurm_node_mem_bytes(int node_size) noexcept {
  // SLURM_MEM_PER_NODE is in MiB.
  const std::uint64_t mem_per_node_mb = parse_env_u64("SLURM_MEM_PER_NODE");
  if (mem_per_node_mb > 0) {
    return mem_per_node_mb * 1024ull * 1024ull;
  }
  // SLURM_MEM_PER_CPU is in MiB; multiply by SLURM_CPUS_ON_NODE (or local MPI ranks).
  const std::uint64_t mem_per_cpu_mb = parse_env_u64("SLURM_MEM_PER_CPU");
  if (mem_per_cpu_mb > 0) {
    std::uint64_t cpus_on_node = parse_env_u64("SLURM_CPUS_ON_NODE");
    if (cpus_on_node == 0) {
      cpus_on_node = parse_env_u64("SLURM_JOB_CPUS_PER_NODE");
    }
    if (cpus_on_node == 0) {
      cpus_on_node = static_cast<std::uint64_t>(std::max(1, node_size));
    }
    return mem_per_cpu_mb * cpus_on_node * 1024ull * 1024ull;
  }
  // SLURM_MEM_PER_GPU in MiB if present.
  const std::uint64_t mem_per_gpu_mb = parse_env_u64("SLURM_MEM_PER_GPU");
  if (mem_per_gpu_mb > 0) {
    std::uint64_t gpus_on_node = parse_env_u64("SLURM_GPUS_ON_NODE");
    if (gpus_on_node == 0) {
      gpus_on_node = static_cast<std::uint64_t>(std::max(1, node_size));
    }
    return mem_per_gpu_mb * gpus_on_node * 1024ull * 1024ull;
  }
  return 0;
}

// Queries CUDA physical PCI Bus ID ("0000:xx:yy.z") via libcuda.so.1 if available
// for logical device ordinal `target_dev`, populating lowercase `pci_bdf_out` and
// sysfs host NUMA node `pci_numa_out` (-1 if unavailable). Returns true if BDF found.
bool query_gpu_pci_bdf_and_numa([[maybe_unused]] int target_dev, std::string &pci_bdf_out,
                                int &pci_numa_out) {
  pci_bdf_out.clear();
  pci_numa_out = -1;
#if defined(__linux__)
  void *lib = dlopen("libcuda.so.1", RTLD_LAZY | RTLD_LOCAL);
  if (lib != nullptr) {
    using CuDeviceGetFn = int (*)(int *, int);
    using CuDeviceGetPCIBusIdFn = int (*)(char *, int, int);
    auto fn_get = reinterpret_cast<CuDeviceGetFn>(dlsym(lib, "cuDeviceGet"));
    auto fn_pci = reinterpret_cast<CuDeviceGetPCIBusIdFn>(dlsym(lib, "cuDeviceGetPCIBusId"));
    if (fn_get != nullptr && fn_pci != nullptr) {
      int cu_dev = 0;
      char bdf[64] = {};
      if (fn_get(&cu_dev, target_dev) == 0 && fn_pci(bdf, sizeof(bdf), cu_dev) == 0 &&
          bdf[0] != '\0') {
        for (char &c : bdf) {
          if (c == '\0') {
            break;
          }
          c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
        }
        pci_bdf_out = bdf;
      }
    }
    dlclose(lib);
  }
  // Resolve the host NUMA domain from sysfs PCI metadata when a valid BDF was found.
  if (!pci_bdf_out.empty()) {
    const std::string sys_path = "/sys/bus/pci/devices/" + pci_bdf_out + "/numa_node";
    std::string numa_txt;
    if (read_first_line_file(sys_path.c_str(), numa_txt)) {
      char *end = nullptr;
      const auto n = static_cast<std::int64_t>(std::strtol(numa_txt.c_str(), &end, 10));
      if (end != numa_txt.c_str() && n >= 0 && n <= 4096) {
        pci_numa_out = static_cast<int>(n);
      }
    }
    return true;
  }
#endif
  return false;
}

// Determines the calling process's primary Linux NUMA node by intersecting its
// sched_getaffinity CPU mask against /sys/devices/system/node/node<n>/cpulist for
// n in [0, 64). Returns the node ID with largest CPU overlap, or -1 if unavailable.
int detect_linux_cpu_affinity_numa() noexcept {
#if defined(__linux__)
  cpu_set_t mask;
  CPU_ZERO(&mask);
  if (sched_getaffinity(0, sizeof(mask), &mask) != 0) {
    return -1;
  }
  int best_node = -1;
  int best_overlap = 0;
  for (int n = 0; n < 64; ++n) {
    char path[128];
    std::snprintf(path, sizeof(path), "/sys/devices/system/node/node%d/cpulist", n);
    std::string txt;
    if (!read_first_line_file(path, txt)) {
      if (n > 0) {
        break;
      }
      continue;
    }
    std::vector<int> cpus;
    if (!ParseLinuxCpuList(txt.c_str(), cpus)) {
      continue;
    }
    // Count CPUs shared between this NUMA node and the calling rank's affinity mask.
    int overlap = 0;
    for (int c : cpus) {
      if (c >= 0 && c < CPU_SETSIZE && CPU_ISSET(c, &mask)) {
        ++overlap;
      }
    }
    if (overlap > best_overlap) {
      best_overlap = overlap;
      best_node = n;
    }
  }
  return best_node;
#else
  return -1;
#endif
}

struct LocalStagingKalmanState {
  std::mutex mtx;
  double gamma_hat = 2.5e-11;  // s/byte (~40 GB/s initial prior)
  double P_var = 2.5e-22;
};

LocalStagingKalmanState &staging_kalman_state() noexcept {
  static LocalStagingKalmanState st;
  return st;
}

}  // namespace

// ============================================================================
// Pure Topology & Memory-Ceiling Parsers
// ============================================================================

bool ParseSlurmTopologyAddr(const char *addr, std::string &group_key_out,
                            std::string &switch_key_out) {
  group_key_out.clear();
  switch_key_out.clear();
  const std::string trimmed = trim_ascii(addr);
  if (trimmed.empty()) {
    return false;
  }
  const std::vector<std::string> toks = split_char(trimmed, '.');
  for (const std::string &t : toks) {
    if (t.empty()) {
      return false;
    }
  }
  if (toks.size() == 2u) {
    // leaf.node
    group_key_out = "g0";
    switch_key_out = toks[0];
    return true;
  }
  if (toks.size() == 3u) {
    // Dragonfly or 2-tier Fat-Tree: group.leaf.node
    group_key_out = toks[0];
    switch_key_out = toks[0] + "." + toks[1];
    return true;
  }
  if (toks.size() >= 4u) {
    // 3-tier Fat-Tree: core.agg(pod).leaf.node
    const std::size_t n = toks.size();
    group_key_out = toks[n - 3u];
    switch_key_out = toks[n - 3u] + "." + toks[n - 2u];
    return true;
  }
  return false;
}

// Parses an HPE Cray EX xname (x<cab>c<chassis>[s<slot>b<blade>n<node>...]) into
// lowercase cabinet (`group_key_out`) and cabinet+chassis (`switch_key_out`) keys.
// Returns false if `xname` does not match the x<digits>c<digits> prefix format.
bool ParseCrayXname(const char *xname, std::string &group_key_out, std::string &switch_key_out) {
  group_key_out.clear();
  switch_key_out.clear();
  const std::string s = trim_ascii(xname);
  // Expected HPE Cray EX format: x<cab>c<chassis>[s<slot>b<blade>n<node>...]
  if (s.size() < 4u || (s[0] != 'x' && s[0] != 'X')) {
    return false;
  }
  std::size_t pos = 1u;
  while (pos < s.size() && std::isdigit(static_cast<unsigned char>(s[pos]))) {
    ++pos;
  }
  if (pos == 1u || pos >= s.size() || (s[pos] != 'c' && s[pos] != 'C')) {
    return false;
  }
  const std::size_t cab_end = pos;
  ++pos;
  const std::size_t ch_begin = pos;
  while (pos < s.size() && std::isdigit(static_cast<unsigned char>(s[pos]))) {
    ++pos;
  }
  if (pos == ch_begin) {
    return false;
  }
  std::string cab = s.substr(0, cab_end);
  std::string chassis = s.substr(0, pos);
  for (char &c : cab) {
    c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  }
  for (char &c : chassis) {
    c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  }
  group_key_out = cab;
  switch_key_out = chassis;
  return true;
}

// Decodes an HPE Slingshot locally administered algorithmic MAC (02:xx:xx:GG:SS:PP)
// into fabric group ID `group_id_out` (octet 3) and 16-bit switch ID `switch_id_out`
// (octets 3 and 4). Returns false on malformed hex octets or non-0x02 first byte.
bool ParseSlingshotAmaMac(const char *mac_str, int &group_id_out, int &switch_id_out) {
  group_id_out = -1;
  switch_id_out = -1;
  const std::string s = trim_ascii(mac_str);
  if (s.empty()) {
    return false;
  }
  const std::vector<std::string> octs = split_char(s, ':');
  if (octs.size() != 6u) {
    return false;
  }
  std::uint32_t bytes[6] = {};
  for (std::size_t i = 0; i < 6u; ++i) {
    if (octs[i].empty() || octs[i].size() > 2u) {
      return false;
    }
    char *end = nullptr;
    const auto v = static_cast<std::int64_t>(std::strtol(octs[i].c_str(), &end, 16));
    if (end == octs[i].c_str() || *end != '\0' || v < 0 || v > 255) {
      return false;
    }
    bytes[i] = static_cast<std::uint32_t>(v);
  }
  // HPE Slingshot Locally Administered Algorithmic MAC Address (02:...:GG:SS:PP).
  if (bytes[0] != 0x02u) {
    return false;
  }
  group_id_out = static_cast<int>(bytes[3]);
  switch_id_out = static_cast<int>((bytes[3] << 8u) | bytes[4]);
  return true;
}

// Extracts heuristic `(group_key_out, rack_key_out)` labels from a hostname after
// stripping any FQDN domain suffix and lowercasing. Supports TACC (c301-004), GT PACE
// data-center (atl1-1-02-004-21-0), and generic <prefix>-<digits> naming schemes.
// Returns false when the hostname lacks a recognized trailing numeric node suffix.
bool ParseHostnameRackPrefix(const char *hostname, std::string &group_key_out,
                             std::string &rack_key_out) {
  group_key_out.clear();
  rack_key_out.clear();
  std::string h = trim_ascii(hostname);
  if (h.empty()) {
    return false;
  }
  // Strip FQDN domain suffix.
  const std::size_t dot = h.find('.');
  if (dot != std::string::npos) {
    h.resize(dot);
  }
  for (char &c : h) {
    c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  }
  const std::vector<std::string> toks = split_char(h, '-');
  if (toks.size() == 2u) {
    // TACC style: c301-004 -> rack = c301, group = c3 (hundreds pod) or g0.
    if (toks[0].empty() || !is_all_digits(toks[1])) {
      return false;
    }
    rack_key_out = toks[0];
    if (toks[0].size() >= 3u && std::isalpha(static_cast<unsigned char>(toks[0][0])) &&
        std::isdigit(static_cast<unsigned char>(toks[0][1]))) {
      group_key_out = toks[0].substr(0, 2u);
    } else {
      group_key_out = "g0";
    }
    return true;
  }
  if (toks.size() >= 5u && is_all_digits(toks[toks.size() - 1u]) &&
      is_all_digits(toks[toks.size() - 2u])) {
    // GT PACE / data-center style: atl1-1-02-004-21-0 -> group = atl1-1-02, rack = atl1-1-02-004.
    const std::size_t rack_tokens = toks.size() - 2u;
    std::string rack;
    std::string grp;
    for (std::size_t i = 0; i < rack_tokens; ++i) {
      if (i > 0) {
        rack.push_back('-');
      }
      rack += toks[i];
      if (i + 1u < rack_tokens) {
        if (i > 0) {
          grp.push_back('-');
        }
        grp += toks[i];
      }
    }
    rack_key_out = rack;
    group_key_out = grp.empty() ? std::string("g0") : grp;
    return true;
  }
  if (toks.size() >= 3u && is_all_digits(toks.back())) {
    std::string rack;
    for (std::size_t i = 0; i + 1u < toks.size(); ++i) {
      if (i > 0) {
        rack.push_back('-');
      }
      rack += toks[i];
    }
    rack_key_out = rack;
    group_key_out = toks[0];
    return true;
  }
  return false;
}

// Parses a Linux sysfs cpulist string of comma-separated CPU IDs and inclusive a-b
// ranges (e.g., "0-3,8,10-11") into `cpus_out`. Rejects negative values, CPU IDs
// above 65536, inverted ranges, and range spans exceeding 16384 to bound memory.
bool ParseLinuxCpuList(const char *cpulist_text, std::vector<int> &cpus_out) {
  cpus_out.clear();
  const std::string s = trim_ascii(cpulist_text);
  if (s.empty()) {
    return false;
  }
  const std::vector<std::string> parts = split_char(s, ',');
  for (const std::string &part : parts) {
    if (part.empty()) {
      continue;
    }
    const std::size_t dash = part.find('-');
    if (dash == std::string::npos) {
      if (!is_all_digits(part)) {
        return false;
      }
      char *end = nullptr;
      const auto val = static_cast<std::int64_t>(std::strtol(part.c_str(), &end, 10));
      if (end == part.c_str() || *end != '\0' || val < 0 || val > 65536) {
        return false;
      }
      cpus_out.push_back(static_cast<int>(val));
    } else {
      // Expand inclusive "a-b" range after validating numeric bounds and span limit.
      const std::string a_str = part.substr(0, dash);
      const std::string b_str = part.substr(dash + 1u);
      if (!is_all_digits(a_str) || !is_all_digits(b_str)) {
        return false;
      }
      char *end_a = nullptr;
      char *end_b = nullptr;
      const auto a64 = static_cast<std::int64_t>(std::strtol(a_str.c_str(), &end_a, 10));
      const auto b64 = static_cast<std::int64_t>(std::strtol(b_str.c_str(), &end_b, 10));
      if (end_a == a_str.c_str() || *end_a != '\0' || end_b == b_str.c_str() || *end_b != '\0' ||
          a64 < 0 || b64 < a64 || (b64 - a64) > 16384) {
        return false;
      }
      const int a = static_cast<int>(a64);
      const int b = static_cast<int>(b64);
      for (int c = a; c <= b; ++c) {
        cpus_out.push_back(c);
      }
    }
  }
  return !cpus_out.empty();
}

// Computes the usable per-node host RAM ceiling in bytes as 85% of the minimum
// positive ceiling (< 1 EiB) across /proc/meminfo, cgroup v2, cgroup v1 (ignored
// when it exceeds physical MemTotal), and the Slurm allocation. Returns 0 if none.
std::uint64_t ComputeUsableNodeRamBytes(std::uint64_t proc_meminfo_bytes,
                                        std::uint64_t cgroup_v2_max_bytes,
                                        std::uint64_t cgroup_v1_limit_bytes,
                                        std::uint64_t slurm_node_mem_bytes) noexcept {
  std::uint64_t eff = 0;
  constexpr std::uint64_t kOneExbibyte = static_cast<std::uint64_t>(1u) << 60u;
  auto clamp_positive = [&](std::uint64_t candidate) {
    if (candidate == 0 || candidate >= kOneExbibyte) {
      return;
    }
    if (eff == 0 || candidate < eff) {
      eff = candidate;
    }
  };
  clamp_positive(proc_meminfo_bytes);
  clamp_positive(cgroup_v2_max_bytes);
  // Ignore cgroup v1 unconstrained defaults that exceed physical MemTotal.
  if (proc_meminfo_bytes == 0 || cgroup_v1_limit_bytes <= proc_meminfo_bytes) {
    clamp_positive(cgroup_v1_limit_bytes);
  }
  clamp_positive(slurm_node_mem_bytes);
  if (eff == 0) {
    return 0;
  }
  return static_cast<std::uint64_t>(0.85 * static_cast<double>(eff));
}

// Computes per-rank usable GPU VRAM in bytes as 90% of `gpu_total_vram_bytes`
// split evenly across `ranks_sharing_gpu` (clamped >= 1). Returns 0 if CPU-only.
double ComputeUsableRankVramBytes(std::uint64_t gpu_total_vram_bytes,
                                  int ranks_sharing_gpu) noexcept {
  if (gpu_total_vram_bytes == 0) {
    return 0.0;
  }
  const int k = (ranks_sharing_gpu > 1) ? ranks_sharing_gpu : 1;
  return (0.90 * static_cast<double>(gpu_total_vram_bytes)) / static_cast<double>(k);
}

// ============================================================================
// CSR Topology Construction & Tier Distance
// ============================================================================

// Purpose:
//   Builds a canonical TopologyInfo hierarchy and CSR adjacency tables from raw
//   per-rank location metadata, plus per-rank VRAM and per-node RAM byte budgets.
//   Called by both live discovery and synthetic unit-test topology builders.
//
// Ordering & Hierarchy Invariants:
//   Raw IDs need not be contiguous or globally unique across parents; composite
//   tuple keys map (group), (gid, switch), (gid, sid, node), and (gid, sid, nid,
//   numa) to dense 0-based IDs forming a strict tree. Lexicographic sorting by
//   (group, switch, node, numa, gpu_domain, local_rank, mpi_rank) defines
//   `topo_to_mpi_rank` and its inverse `mpi_to_topo_index`.
//
// Algorithm Steps:
//   Step 1: Return a degenerate single-rank topology if `raw_locs` is empty.
//   Step 2: Sort ranks lexicographically and remap raw IDs into dense tree IDs.
//   Step 3: Build inverse rank maps and downward parent-to-child CSR tables.
//   Step 4: Build topology-canonical node->ranks and numa->ranks CSR tables.
//   Step 5: Attach clamped non-negative per-rank VRAM and per-node RAM budgets.
//
// Residency & Determinism:
//   Pure host CPU transformation with no MPI, OpenMP, or GPU calls; identical
//   input vectors produce bit-identical CSR arrays and canonical orderings.
TopologyInfo BuildTopologyFromLocations(const std::vector<RankLocation> &raw_locs,
                                        const std::vector<double> &rank_vram_usable,
                                        const std::vector<double> &node_ram_usable,
                                        bool gpu_active) {
  TopologyInfo info;
  const int P = static_cast<int>(raw_locs.size());
  // Step 1: Guard empty input with a valid single-rank degenerate CSR topology.
  if (P <= 0) {
    info.ranks.resize(1);
    info.topo_to_mpi_rank = {0};
    info.mpi_to_topo_index = {0};
    info.group_switch_offsets = {0, 1};
    info.group_switches = {0};
    info.switch_node_offsets = {0, 1};
    info.switch_nodes = {0};
    info.node_numa_offsets = {0, 1};
    info.node_numas = {0};
    info.node_rank_offsets = {0, 1};
    info.node_ranks = {0};
    info.numa_rank_offsets = {0, 1};
    info.numa_ranks = {0};
    info.switch_to_group = {0};
    info.node_to_switch = {0};
    info.node_to_group = {0};
    info.numa_to_node = {0};
    info.per_rank_vram_usable_bytes = {0.0};
    info.per_node_ram_usable_bytes = {0.0};
    return info;
  }

  info.num_ranks = P;
  info.gpu_active = gpu_active;
  info.ranks = raw_locs;

  // Step 2: Canonicalize group_id, switch_id (within group), node_id (within switch),
  // and numa_id (within node) into contiguous 0-based indices forming a strict tree.
  std::map<int, int> group_remap;
  std::map<std::pair<int, int>, int> switch_remap;
  std::map<std::tuple<int, int, int>, int> node_remap;
  std::map<std::tuple<int, int, int, int>, int> numa_remap;

  // Sort a permutation of ranks by raw hierarchical location so dense IDs follow topology order.
  std::vector<int> order(static_cast<std::size_t>(P));
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    const RankLocation &la = raw_locs[static_cast<std::size_t>(a)];
    const RankLocation &lb = raw_locs[static_cast<std::size_t>(b)];
    if (la.group_id != lb.group_id) {
      return la.group_id < lb.group_id;
    }
    if (la.switch_id != lb.switch_id) {
      return la.switch_id < lb.switch_id;
    }
    if (la.node_id != lb.node_id) {
      return la.node_id < lb.node_id;
    }
    if (la.numa_id != lb.numa_id) {
      return la.numa_id < lb.numa_id;
    }
    if (la.gpu_domain_id != lb.gpu_domain_id) {
      return la.gpu_domain_id < lb.gpu_domain_id;
    }
    if (la.local_rank != lb.local_rank) {
      return la.local_rank < lb.local_rank;
    }
    return la.mpi_rank < lb.mpi_rank;
  });

  std::vector<int> raw_node_of_dense_node;

  for (int ti = 0; ti < P; ++ti) {
    const int r = order[static_cast<std::size_t>(ti)];
    const RankLocation &raw = raw_locs[static_cast<std::size_t>(r)];

    // Composite parent-qualified keys prevent raw child-ID collisions across parents.
    auto [git, g_ins] = group_remap.emplace(raw.group_id, static_cast<int>(group_remap.size()));
    const int gid = git->second;

    auto [sit, s_ins] = switch_remap.emplace(std::make_pair(gid, raw.switch_id),
                                             static_cast<int>(switch_remap.size()));
    const int sid = sit->second;
    if (s_ins) {
      info.switch_to_group.push_back(gid);
    }

    auto [nit, n_ins] = node_remap.emplace(std::make_tuple(gid, sid, raw.node_id),
                                           static_cast<int>(node_remap.size()));
    const int nid = nit->second;
    if (n_ins) {
      info.node_to_switch.push_back(sid);
      info.node_to_group.push_back(gid);
      raw_node_of_dense_node.push_back(raw.node_id);
    }

    auto [mit, m_ins] = numa_remap.emplace(std::make_tuple(gid, sid, nid, raw.numa_id),
                                           static_cast<int>(numa_remap.size()));
    const int mid = mit->second;
    if (m_ins) {
      info.numa_to_node.push_back(nid);
    }

    RankLocation &dst = info.ranks[static_cast<std::size_t>(r)];
    dst.mpi_rank = r;
    dst.topo_index = ti;
    dst.group_id = gid;
    dst.switch_id = sid;
    dst.node_id = nid;
    dst.numa_id = mid;
    dst.ranks_sharing_gpu = std::max(1, raw.ranks_sharing_gpu);
  }

  info.num_groups = static_cast<int>(group_remap.size());
  info.num_switches = static_cast<int>(switch_remap.size());
  info.num_nodes = static_cast<int>(node_remap.size());
  info.num_numas = static_cast<int>(numa_remap.size());

  // Step 3: Record inverse rank map and build downward CSRs in O(parents + children).
  info.topo_to_mpi_rank = order;
  info.mpi_to_topo_index.assign(static_cast<std::size_t>(P), 0);
  for (int ti = 0; ti < P; ++ti) {
    info.mpi_to_topo_index[static_cast<std::size_t>(order[static_cast<std::size_t>(ti)])] = ti;
  }

  auto build_csr = [](int num_parents, const std::vector<int> &child_to_parent,
                      std::vector<int> &offsets, std::vector<int> &children) {
    offsets.assign(static_cast<std::size_t>(num_parents) + 1u, 0);
    const int nc = static_cast<int>(child_to_parent.size());
    for (int c = 0; c < nc; ++c) {
      const int p = child_to_parent[static_cast<std::size_t>(c)];
      if (p >= 0 && p < num_parents) {
        ++offsets[static_cast<std::size_t>(p) + 1u];
      }
    }
    for (int p = 0; p < num_parents; ++p) {
      offsets[static_cast<std::size_t>(p) + 1u] += offsets[static_cast<std::size_t>(p)];
    }
    children.assign(static_cast<std::size_t>(nc), 0);
    std::vector<int> cursor = offsets;
    for (int c = 0; c < nc; ++c) {
      const int p = child_to_parent[static_cast<std::size_t>(c)];
      if (p >= 0 && p < num_parents) {
        children[static_cast<std::size_t>(cursor[static_cast<std::size_t>(p)]++)] = c;
      }
    }
  };

  build_csr(info.num_groups, info.switch_to_group, info.group_switch_offsets, info.group_switches);
  build_csr(info.num_switches, info.node_to_switch, info.switch_node_offsets, info.switch_nodes);
  build_csr(info.num_nodes, info.numa_to_node, info.node_numa_offsets, info.node_numas);

  // Step 4: Build node -> ranks and numa -> ranks CSRs in topology-canonical order.
  info.node_rank_offsets.assign(static_cast<std::size_t>(info.num_nodes) + 1u, 0);
  info.numa_rank_offsets.assign(static_cast<std::size_t>(info.num_numas) + 1u, 0);
  for (int ti = 0; ti < P; ++ti) {
    const int r = order[static_cast<std::size_t>(ti)];
    const RankLocation &loc = info.ranks[static_cast<std::size_t>(r)];
    ++info.node_rank_offsets[static_cast<std::size_t>(loc.node_id) + 1u];
    ++info.numa_rank_offsets[static_cast<std::size_t>(loc.numa_id) + 1u];
  }
  for (int n = 0; n < info.num_nodes; ++n) {
    info.node_rank_offsets[static_cast<std::size_t>(n) + 1u] +=
        info.node_rank_offsets[static_cast<std::size_t>(n)];
  }
  for (int m = 0; m < info.num_numas; ++m) {
    info.numa_rank_offsets[static_cast<std::size_t>(m) + 1u] +=
        info.numa_rank_offsets[static_cast<std::size_t>(m)];
  }
  info.node_ranks.assign(static_cast<std::size_t>(P), 0);
  info.numa_ranks.assign(static_cast<std::size_t>(P), 0);
  std::vector<int> ncur = info.node_rank_offsets;
  std::vector<int> mcur = info.numa_rank_offsets;
  for (int ti = 0; ti < P; ++ti) {
    const int r = order[static_cast<std::size_t>(ti)];
    const RankLocation &loc = info.ranks[static_cast<std::size_t>(r)];
    info.node_ranks[static_cast<std::size_t>(ncur[static_cast<std::size_t>(loc.node_id)]++)] = r;
    info.numa_ranks[static_cast<std::size_t>(mcur[static_cast<std::size_t>(loc.numa_id)]++)] = r;
  }

  // Step 5: Attach clamped VRAM (bytes/rank) and RAM (bytes/node) budgets; map dense
  // node IDs back through `raw_node_of_dense_node` to match caller-supplied ordering.
  info.per_rank_vram_usable_bytes.assign(static_cast<std::size_t>(P), 0.0);
  for (int r = 0; r < P; ++r) {
    if (static_cast<std::size_t>(r) < rank_vram_usable.size()) {
      info.per_rank_vram_usable_bytes[static_cast<std::size_t>(r)] =
          std::max(0.0, rank_vram_usable[static_cast<std::size_t>(r)]);
    }
  }

  info.per_node_ram_usable_bytes.assign(static_cast<std::size_t>(info.num_nodes), 0.0);
  for (int nid = 0; nid < info.num_nodes; ++nid) {
    const int raw_n = raw_node_of_dense_node[static_cast<std::size_t>(nid)];
    if (raw_n >= 0 && static_cast<std::size_t>(raw_n) < node_ram_usable.size()) {
      info.per_node_ram_usable_bytes[static_cast<std::size_t>(nid)] =
          std::max(0.0, node_ram_usable[static_cast<std::size_t>(raw_n)]);
    } else if (static_cast<std::size_t>(nid) < node_ram_usable.size()) {
      info.per_node_ram_usable_bytes[static_cast<std::size_t>(nid)] =
          std::max(0.0, node_ram_usable[static_cast<std::size_t>(nid)]);
    }
  }

  return info;
}

// Constructs a balanced synthetic cluster topology with dimensions (G, S, N, M, R),
// clamping each count >= 1, with usable per-rank VRAM and per-node RAM in bytes.
// When `cyclic_ranks` is true, MPI ranks are assigned round-robin across nodes;
// GPU domains group `ranks_sharing_gpu` consecutive local ranks when VRAM > 0.
TopologyInfo BuildSyntheticTopology(int num_groups, int switches_per_group, int nodes_per_switch,
                                    int numas_per_node, int ranks_per_numa,
                                    double rank_vram_usable_bytes, double node_ram_usable_bytes,
                                    bool cyclic_ranks, int ranks_sharing_gpu) {
  const int G = std::max(1, num_groups);
  const int S = std::max(1, switches_per_group);
  const int N = std::max(1, nodes_per_switch);
  const int M = std::max(1, numas_per_node);
  const int R = std::max(1, ranks_per_numa);
  const int total_nodes = G * S * N;
  const int ranks_per_node = M * R;
  const int P = total_nodes * ranks_per_node;
  const int k_share = std::max(1, ranks_sharing_gpu);

  std::vector<RankLocation> locs(static_cast<std::size_t>(P));
  int seq_idx = 0;
  for (int g = 0; g < G; ++g) {
    for (int s = 0; s < S; ++s) {
      const int sw_id = g * S + s;
      for (int n = 0; n < N; ++n) {
        const int node_id = sw_id * N + n;
        for (int m = 0; m < M; ++m) {
          for (int r = 0; r < R; ++r) {
            // Map node-local rank into either cyclic (node-major stride) or block MPI order.
            const int local_r = m * R + r;
            const int mpi_r = cyclic_ranks ? (local_r * total_nodes + node_id) : seq_idx;
            ++seq_idx;
            RankLocation loc;
            loc.mpi_rank = mpi_r;
            loc.group_id = g;
            loc.switch_id = sw_id;
            loc.node_id = node_id;
            loc.numa_id = m;
            loc.gpu_domain_id = (rank_vram_usable_bytes > 0.0) ? (local_r / k_share) : -1;
            loc.local_rank = local_r;
            loc.ranks_sharing_gpu = k_share;
            locs[static_cast<std::size_t>(mpi_r)] = loc;
          }
        }
      }
    }
  }

  const std::vector<double> vram_vec(static_cast<std::size_t>(P), rank_vram_usable_bytes);
  const std::vector<double> ram_vec(static_cast<std::size_t>(total_nodes), node_ram_usable_bytes);
  return BuildTopologyFromLocations(locs, vram_vec, ram_vec, rank_vram_usable_bytes > 0.0);
}

// Returns discrete communication tier distance d in {0..5} between `rank_u` and
// `rank_v`: 0 same rank, 1 same active GPU domain or NUMA, 2 same node, 3 same
// switch, 4 same group, and 5 inter-group or out-of-range rank index.
int RankPairTierDistance(const TopologyInfo &topo, int rank_u, int rank_v) noexcept {
  if (rank_u == rank_v) {
    return 0;
  }
  if (rank_u < 0 || rank_v < 0 || rank_u >= topo.num_ranks || rank_v >= topo.num_ranks) {
    return 5;
  }
  const RankLocation &u = topo.ranks[static_cast<std::size_t>(rank_u)];
  const RankLocation &v = topo.ranks[static_cast<std::size_t>(rank_v)];
  if (u.node_id == v.node_id) {
    if ((topo.gpu_active && u.gpu_domain_id >= 0 && u.gpu_domain_id == v.gpu_domain_id) ||
        u.numa_id == v.numa_id) {
      return 1;
    }
    return 2;
  }
  if (u.switch_id == v.switch_id) {
    return 3;
  }
  if (u.group_id == v.group_id) {
    return 4;
  }
  return 5;
}

// ============================================================================
// Live Hardware Topology Discovery Cascade
// ============================================================================

namespace {

struct CachedTopology {
  bool valid = false;
  int r_per_numa = -1;
  int n_per_sw = -1;
  int sw_per_grp = -1;
  bool gpu_was_active = false;
  TopologyInfo info;
};

CachedTopology &cached_topology_instance() noexcept {
  static CachedTopology ct;
  return ct;
}

#if defined(__linux__)
// Probes /sys/class/net/hsn0..7/address for the first HPE Slingshot algorithmic MAC
// carrying fabric group and switch IDs (Linux only). Returns true on match.
bool discover_slingshot_hsn_ama(int &group_out, int &switch_out) {
  for (int nic = 0; nic < 8; ++nic) {
    char path[128];
    std::snprintf(path, sizeof(path), "/sys/class/net/hsn%d/address", nic);
    std::string mac;
    if (read_first_line_file(path, mac) &&
        ParseSlingshotAmaMac(mac.c_str(), group_out, switch_out)) {
      return true;
    }
  }
  return false;
}
#endif

}  // namespace

// Purpose:
//   Discovers, caches, and returns the live 6-tier hardware topology, usable node
//   RAM budgets (bytes), and usable per-rank GPU VRAM budgets (bytes) for runtime
//   LoadBalancing = 5 placement. Reuses the cached result unless `force_rediscover`
//   is true or any override / GPU-active state differs from the cached build.
//
// Discovery Cascade & Memory Ceilings:
//   - Node RAM ceiling = 0.85 * min(MemTotal, cgroup v2, cgroup v1, Slurm cap).
//   - Rank VRAM ceiling = (0.90 * total_vram) / ranks_sharing_gpu via node_comm()
//     exchange of PCI BDF (or device ordinal) keys to account for MPS sharing.
//   - Switch/group keys prefer explicit sources (SLURM_TOPOLOGY_ADDR, Cray xname,
//     Slingshot HSN AMA; explicit_source=2) over hostname rack prefixes (source=1,
//     accepted only when > 2 nodes span 1 < unique_racks < num_nodes), then fall
//     back to a single flat group/switch (source=0).
//   - Explicit `nodes_per_switch_override` and `switches_per_group_override` replace
//     discovered IDs when positive.
//
// Algorithm Steps:
//   Step 1: Compute usable local node RAM ceiling (bytes) from OS and Slurm limits.
//   Step 2: Query local GPU PCI BDF/VRAM and count ranks sharing each GPU per node.
//   Step 3: Determine local NUMA domain via override, GPU PCI affinity, MPI HW-guided
//           split, or Linux CPU affinity overlap.
//   Step 4: Probe node-leader switch/group keys and broadcast unified node maps.
//   Step 5: Apply explicit switch/group override strides to node IDs if requested.
//   Step 6: Gather fixed-size RankGatherPOD records over world() and build CSRs.
//
// MPI / OpenMP / GPU Residency:
//   Collective over node_comm(), node_leader_comm(), and world(); all ranks must
//   pass identical overrides and `force_rediscover`. Single-threaded static cache:
//   invoke outside OpenMP parallel regions. GPU BDF is queried lazily via libcuda.
const TopologyInfo &DiscoverHardwareTopology(int ranks_per_numa_override,
                                             int nodes_per_switch_override,
                                             int switches_per_group_override,
                                             bool force_rediscover) {
  CachedTopology &cache = cached_topology_instance();
  const bool gpu_on = enzo::target::gpu_active();
  if (!force_rediscover && cache.valid && cache.r_per_numa == ranks_per_numa_override &&
      cache.n_per_sw == nodes_per_switch_override &&
      cache.sw_per_grp == switches_per_group_override && cache.gpu_was_active == gpu_on) {
    return cache.info;
  }

  auto &mpi_topo = enzo::mpi::Topology::ensure_initialized();
  const int P = mpi_topo.world_size();
  const int my_rank = mpi_topo.world_rank();
  const int local_rank = mpi_topo.node_rank();
  const int node_size = mpi_topo.node_size();
  const int node_id = mpi_topo.node_id();
  const int num_nodes = mpi_topo.num_nodes();

  // Step 1: Hardware RAM ceiling for this node (Slurm + cgroup v1/v2 + /proc/meminfo).
  const std::uint64_t proc_ram = query_proc_meminfo_bytes();
  const std::uint64_t cg2_ram = query_cgroup_v2_memory_max_bytes();
  const std::uint64_t cg1_ram = query_cgroup_v1_memory_limit_bytes();
  const std::uint64_t slurm_ram = query_slurm_node_mem_bytes(node_size);
  const double local_node_usable_ram =
      static_cast<double>(ComputeUsableNodeRamBytes(proc_ram, cg2_ram, cg1_ram, slurm_ram));

  // Step 2: Accelerator / MPS VRAM sharing & NUMA discovery on this node.
  int my_gpu_domain = -1;
  int my_sharing_gpu = 1;
  double my_usable_vram = 0.0;
  int pci_numa = -1;

  if (gpu_on) {
    std::size_t free_b = 0;
    std::size_t total_b = 0;
    const bool have_vram = enzo::device_pool::query_vram_info(&free_b, &total_b);
    const int tgt_dev = enzo::target::target_device();
    std::string bdf;
    query_gpu_pci_bdf_and_numa(tgt_dev, bdf, pci_numa);

    // Exchange GPU identity key across node_comm() to count ranks_sharing_gpu (MPS / single-GPU).
    char my_gpu_key[64] = {};
    if (!bdf.empty()) {
      std::snprintf(my_gpu_key, sizeof(my_gpu_key), "pci:%s", bdf.c_str());
    } else {
      std::snprintf(my_gpu_key, sizeof(my_gpu_key), "dev:%d", tgt_dev);
    }

#ifdef USE_MPI
    // Allgather keys on node_comm() to map shared GPUs (MPS) to one local domain ID.
    if (node_size > 1 && mpi_topo.node_comm() != MPI_COMM_NULL) {
      std::vector<char> all_keys(static_cast<std::size_t>(node_size) * 64u, '\0');
      MPI_Allgather(my_gpu_key, 64, MPI_CHAR, all_keys.data(), 64, MPI_CHAR, mpi_topo.node_comm());
      std::map<std::string, int> key_to_dom;
      std::map<std::string, int> key_counts;
      for (int lr = 0; lr < node_size; ++lr) {
        const std::string k(&all_keys[static_cast<std::size_t>(lr) * 64u]);
        key_to_dom.emplace(k, static_cast<int>(key_to_dom.size()));
        ++key_counts[k];
      }
      const std::string mk(my_gpu_key);
      my_gpu_domain = key_to_dom[mk];
      my_sharing_gpu = std::max(1, key_counts[mk]);
    } else
#endif
    {
      my_gpu_domain = 0;
      my_sharing_gpu = 1;
    }

    if (have_vram && total_b > 0) {
      my_usable_vram =
          ComputeUsableRankVramBytes(static_cast<std::uint64_t>(total_b), my_sharing_gpu);
    }
  }

  // Step 3: Local NUMA domain (override -> GPU PCI -> MPI hwloc split -> CPU mask).
  int my_local_numa = -1;
  if (ranks_per_numa_override > 0) {
    my_local_numa = local_rank / ranks_per_numa_override;
  } else if (gpu_on && pci_numa >= 0) {
    my_local_numa = pci_numa;
  } else {
#if defined(USE_MPI) && defined(MPI_COMM_TYPE_HW_GUIDED)
    if (node_size > 1 && mpi_topo.node_comm() != MPI_COMM_NULL) {
      MPI_Info hw_info = MPI_INFO_NULL;
      MPI_Comm numa_comm = MPI_COMM_NULL;
      MPI_Info_create(&hw_info);
      MPI_Info_set(hw_info, "mpi_hw_resource_type", "hwloc://NUMANode");
      const int rc = MPI_Comm_split_type(mpi_topo.node_comm(), MPI_COMM_TYPE_HW_GUIDED, local_rank,
                                         hw_info, &numa_comm);
      MPI_Info_free(&hw_info);
      if (rc == MPI_SUCCESS && numa_comm != MPI_COMM_NULL) {
        int sub_rank = 0;
        int sub_leader = local_rank;
        MPI_Comm_rank(numa_comm, &sub_rank);
        if (sub_rank == 0) {
          sub_leader = local_rank;
        }
        MPI_Bcast(&sub_leader, 1, MPI_INT, 0, numa_comm);
        MPI_Comm_free(&numa_comm);
        my_local_numa = sub_leader;
      } else if (numa_comm != MPI_COMM_NULL) {
        MPI_Comm_free(&numa_comm);
      }
    }
#endif
    // Fall back to CPU-mask overlap, then GPU domain or 0 when MPI split is unavailable.
    if (my_local_numa < 0) {
      my_local_numa = detect_linux_cpu_affinity_numa();
    }
    if (my_local_numa < 0) {
      my_local_numa = (my_gpu_domain >= 0) ? my_gpu_domain : 0;
    }
  }

  // Step 4: Switch & group discovery across nodes via node leaders.
  struct NodeStringKeys {
    char group_key[64];
    char switch_key[64];
    char host_group_key[64];
    char host_rack_key[64];
    int explicit_source;  // 2: Slurm/Cray/Slingshot, 1: hostname candidate, 0: fallback
  };
  NodeStringKeys local_nkeys{};
  std::snprintf(local_nkeys.group_key, sizeof(local_nkeys.group_key), "g0");
  std::snprintf(local_nkeys.switch_key, sizeof(local_nkeys.switch_key), "s0");
  local_nkeys.explicit_source = 0;

  if (local_rank == 0) {
    // Prefer authoritative Slurm/Cray/Slingshot topology identifiers (source=2).
    std::string gk;
    std::string sk;
    if (const char *slurm_addr = std::getenv("SLURM_TOPOLOGY_ADDR");
        slurm_addr != nullptr && ParseSlurmTopologyAddr(slurm_addr, gk, sk)) {
      std::snprintf(local_nkeys.group_key, sizeof(local_nkeys.group_key), "%s", gk.c_str());
      std::snprintf(local_nkeys.switch_key, sizeof(local_nkeys.switch_key), "%s", sk.c_str());
      local_nkeys.explicit_source = 2;
    }
#if defined(__linux__)
    if (local_nkeys.explicit_source == 0) {
      std::string xname_txt;
      if (read_first_line_file("/etc/cray/xname", xname_txt) &&
          ParseCrayXname(xname_txt.c_str(), gk, sk)) {
        std::snprintf(local_nkeys.group_key, sizeof(local_nkeys.group_key), "%s", gk.c_str());
        std::snprintf(local_nkeys.switch_key, sizeof(local_nkeys.switch_key), "%s", sk.c_str());
        local_nkeys.explicit_source = 2;
      }
    }
    if (local_nkeys.explicit_source == 0) {
      int ama_g = -1;
      int ama_s = -1;
      if (discover_slingshot_hsn_ama(ama_g, ama_s)) {
        std::snprintf(local_nkeys.group_key, sizeof(local_nkeys.group_key), "ama_g%d", ama_g);
        std::snprintf(local_nkeys.switch_key, sizeof(local_nkeys.switch_key), "ama_s%d", ama_s);
        local_nkeys.explicit_source = 2;
      }
    }
    // Keep hostname prefixes tentative (source=1) pending cluster-wide validation.
    if (local_nkeys.explicit_source == 0) {
      char hname[256] = {};
      if (gethostname(hname, sizeof(hname) - 1) == 0) {
        std::string hgk;
        std::string hrk;
        if (ParseHostnameRackPrefix(hname, hgk, hrk)) {
          std::snprintf(local_nkeys.host_group_key, sizeof(local_nkeys.host_group_key), "%s",
                        hgk.c_str());
          std::snprintf(local_nkeys.host_rack_key, sizeof(local_nkeys.host_rack_key), "%s",
                        hrk.c_str());
          local_nkeys.explicit_source = 1;
        }
      }
    }
#endif
  }

  // Node-leader collective gathers switch/group keys and RAM, then broadcasts locally.
  std::vector<int> node_group_ids(static_cast<std::size_t>(num_nodes), 0);
  std::vector<int> node_switch_ids(static_cast<std::size_t>(num_nodes), 0);
  std::vector<double> all_node_ram(static_cast<std::size_t>(num_nodes), local_node_usable_ram);

#ifdef USE_MPI
  if (P > 1) {
    if (local_rank == 0 && mpi_topo.node_leader_comm() != MPI_COMM_NULL) {
      std::vector<NodeStringKeys> all_nkeys(static_cast<std::size_t>(num_nodes));
      MPI_Allgather(&local_nkeys, static_cast<int>(sizeof(NodeStringKeys)), MPI_BYTE,
                    all_nkeys.data(), static_cast<int>(sizeof(NodeStringKeys)), MPI_BYTE,
                    mpi_topo.node_leader_comm());
      MPI_Allgather(&local_node_usable_ram, 1, MPI_DOUBLE, all_node_ram.data(), 1, MPI_DOUBLE,
                    mpi_topo.node_leader_comm());

      bool all_explicit = true;
      bool all_hostname = true;
      std::map<std::string, int> rack_set;
      for (int n = 0; n < num_nodes; ++n) {
        const NodeStringKeys &nk = all_nkeys[static_cast<std::size_t>(n)];
        if (nk.explicit_source != 2) {
          all_explicit = false;
        }
        if (nk.explicit_source != 1) {
          all_hostname = false;
        } else {
          rack_set.emplace(nk.host_rack_key, 1);
        }
      }

      // Reject hostname racks if all nodes collide into 1 rack or each forms its own.
      const bool valid_hostname_racks = all_hostname && num_nodes > 2 &&
                                        static_cast<int>(rack_set.size()) > 1 &&
                                        static_cast<int>(rack_set.size()) < num_nodes;

      std::map<std::string, int> grp_map;
      std::map<std::string, int> sw_map;
      for (int n = 0; n < num_nodes; ++n) {
        const NodeStringKeys &nk = all_nkeys[static_cast<std::size_t>(n)];
        if (all_explicit) {
          auto [git, g_ins] = grp_map.emplace(nk.group_key, static_cast<int>(grp_map.size()));
          auto [sit, s_ins] = sw_map.emplace(nk.switch_key, static_cast<int>(sw_map.size()));
          node_group_ids[static_cast<std::size_t>(n)] = git->second;
          node_switch_ids[static_cast<std::size_t>(n)] = sit->second;
        } else if (valid_hostname_racks) {
          auto [git, g_ins] = grp_map.emplace(nk.host_group_key, static_cast<int>(grp_map.size()));
          auto [sit, s_ins] = sw_map.emplace(nk.host_rack_key, static_cast<int>(sw_map.size()));
          node_group_ids[static_cast<std::size_t>(n)] = git->second;
          node_switch_ids[static_cast<std::size_t>(n)] = sit->second;
        } else {
          node_group_ids[static_cast<std::size_t>(n)] = 0;
          node_switch_ids[static_cast<std::size_t>(n)] = 0;
        }
      }
    }
    if (node_size > 1 && mpi_topo.node_comm() != MPI_COMM_NULL) {
      MPI_Bcast(node_group_ids.data(), num_nodes, MPI_INT, 0, mpi_topo.node_comm());
      MPI_Bcast(node_switch_ids.data(), num_nodes, MPI_INT, 0, mpi_topo.node_comm());
      MPI_Bcast(all_node_ram.data(), num_nodes, MPI_DOUBLE, 0, mpi_topo.node_comm());
    }
  }
#endif

  // Step 5: Apply explicit switch/group count overrides to dense node indices.
  if (nodes_per_switch_override > 0) {
    for (int n = 0; n < num_nodes; ++n) {
      const int sw = n / nodes_per_switch_override;
      node_switch_ids[static_cast<std::size_t>(n)] = sw;
      if (switches_per_group_override > 0) {
        node_group_ids[static_cast<std::size_t>(n)] = sw / switches_per_group_override;
      }
    }
  } else if (switches_per_group_override > 0) {
    for (int n = 0; n < num_nodes; ++n) {
      node_group_ids[static_cast<std::size_t>(n)] =
          node_switch_ids[static_cast<std::size_t>(n)] / switches_per_group_override;
    }
  }

  // Step 6: Gather fixed-size per-rank POD records across world() via MPI_BYTE.
  struct RankGatherPOD {
    int mpi_rank;
    int group_id;
    int switch_id;
    int node_id;
    int numa_id;
    int gpu_domain_id;
    int local_rank;
    int ranks_sharing_gpu;
    double vram_usable;
  };

  RankGatherPOD my_pod{};
  my_pod.mpi_rank = my_rank;
  my_pod.group_id = node_group_ids[static_cast<std::size_t>(node_id)];
  my_pod.switch_id = node_switch_ids[static_cast<std::size_t>(node_id)];
  my_pod.node_id = node_id;
  my_pod.numa_id = my_local_numa;
  my_pod.gpu_domain_id = my_gpu_domain;
  my_pod.local_rank = local_rank;
  my_pod.ranks_sharing_gpu = my_sharing_gpu;
  my_pod.vram_usable = my_usable_vram;

  std::vector<RankGatherPOD> all_pods(static_cast<std::size_t>(P), my_pod);
#ifdef USE_MPI
  if (P > 1) {
    MPI_Allgather(&my_pod, static_cast<int>(sizeof(RankGatherPOD)), MPI_BYTE, all_pods.data(),
                  static_cast<int>(sizeof(RankGatherPOD)), MPI_BYTE, mpi_topo.world());
  }
#endif

  // Unpack gathered PODs into canonical TopologyInfo and update the static cache.
  std::vector<RankLocation> locs(static_cast<std::size_t>(P));
  std::vector<double> rank_vram(static_cast<std::size_t>(P), 0.0);
  for (int r = 0; r < P; ++r) {
    const RankGatherPOD &p = all_pods[static_cast<std::size_t>(r)];
    RankLocation loc;
    loc.mpi_rank = p.mpi_rank;
    loc.group_id = p.group_id;
    loc.switch_id = p.switch_id;
    loc.node_id = p.node_id;
    loc.numa_id = p.numa_id;
    loc.gpu_domain_id = p.gpu_domain_id;
    loc.local_rank = p.local_rank;
    loc.ranks_sharing_gpu = p.ranks_sharing_gpu;
    locs[static_cast<std::size_t>(r)] = loc;
    rank_vram[static_cast<std::size_t>(r)] = p.vram_usable;
  }

  cache.info = BuildTopologyFromLocations(locs, rank_vram, all_node_ram, gpu_on);
  cache.r_per_numa = ranks_per_numa_override;
  cache.n_per_sw = nodes_per_switch_override;
  cache.sw_per_grp = switches_per_group_override;
  cache.gpu_was_active = gpu_on;
  cache.valid = true;
  return cache.info;
}

// ============================================================================
// Tiered Alpha-Beta Communication Models & Gated < 5 ms Concurrent Calibration
// ============================================================================

TierCommModel MakeAnalyticalTierCommModel() noexcept {
  TierCommModel m;
  // Deterministic structural/CRUX analytical scaling {0, 1, 2, 4, 8, 16}.
  constexpr double kBaseAlpha = 1.0e-6;
  constexpr double kBaseGamma = 2.5e-11;
  m.alpha_sec[0] = 0.0;
  m.gamma_stage_sec_per_byte = kBaseGamma;
  m.gamma_wire_sec_per_byte[0] = 0.0;
  for (int d = 1; d < kNumCommTiers; ++d) {
    const double w = kCruxTierDistanceWeights[static_cast<std::size_t>(d)];
    m.alpha_sec[static_cast<std::size_t>(d)] = w * kBaseAlpha;
    m.gamma_wire_sec_per_byte[static_cast<std::size_t>(d)] = (w - 1.0) * kBaseGamma;
  }
  m.calibrated = false;
  m.deterministic = true;
  return m;
}

// Returns the default uncalibrated decomposed alpha-beta prior (alpha in s/msg,
// gamma_stage and gamma_wire in s/byte) with `deterministic=false` so online
// local staging Kalman updates remain enabled prior to MPI calibration.
TierCommModel MakeDefaultCalibratedPriorModel() noexcept {
  TierCommModel m;
  m.alpha_sec = {0.0, 1.0e-6, 2.0e-6, 4.0e-6, 8.0e-6, 16.0e-6};
  m.gamma_stage_sec_per_byte = 2.5e-11;
  m.gamma_wire_sec_per_byte = {0.0, 1.0e-11, 3.0e-11, 8.0e-11, 1.6e-10, 3.2e-10};
  m.calibrated = false;
  m.deterministic = false;
  return m;
}

// Enforces non-decreasing `alpha_sec` and `gamma_wire_sec_per_byte` across tiers 0..5,
// zeroes tier-0 self-cost, and clamps `gamma_stage_sec_per_byte` to [1e-12, 1e-7] s/byte.
// Uses negated `>=` checks so NaN entries are safely replaced by the previous tier.
void EnforceTierModelMonotonicity(TierCommModel &model) noexcept {
  model.alpha_sec[0] = 0.0;
  model.gamma_wire_sec_per_byte[0] = 0.0;
  model.gamma_stage_sec_per_byte = std::clamp(model.gamma_stage_sec_per_byte, 1.0e-12, 1.0e-7);
  for (int d = 1; d < kNumCommTiers; ++d) {
    const std::size_t idx = static_cast<std::size_t>(d);
    const std::size_t prev = static_cast<std::size_t>(d - 1);
    if (!(model.alpha_sec[idx] >= model.alpha_sec[prev])) {
      model.alpha_sec[idx] = model.alpha_sec[prev];
    }
    if (d == 1 && model.gamma_wire_sec_per_byte[idx] < 0.0) {
      model.gamma_wire_sec_per_byte[idx] = 0.0;
    }
    if (!(model.gamma_wire_sec_per_byte[idx] >= model.gamma_wire_sec_per_byte[prev])) {
      model.gamma_wire_sec_per_byte[idx] = model.gamma_wire_sec_per_byte[prev];
    }
  }
}

TierCommModel &GlobalTierCommModel() noexcept {
  static TierCommModel g_model = MakeDefaultCalibratedPriorModel();
  return g_model;
}

// Purpose:
//   Calibrates contended alpha-beta parameters (`alpha_sec[d]` in s/msg and
//   `gamma_d = gamma_stage + gamma_wire[d]` in s/byte) across populated topology
//   tiers d = 1..5 using concurrent MPI exchanges within a 50 ms wall-clock cap.
//
// Contention & Decomposition Model:
//   Intra-node tiers (d <= 2) pair distinct ranks within each node; inter-node
//   tiers (d >= 3) pair up to 4 representative rank pairs per node pair to avoid
//   cold-QP storms while capturing shared-NIC/PCIe contention. Each tier runs
//   64 B latency probes (6 warmup, 9 timed) and 256 KiB bandwidth probes
//   (4 warmup, 7 timed) through `SendRecvSlabPair` (device-backed with H2D/D2H
//   timing when GPU is active), taking per-pair lower-tertile latency and the
//   global median across participating ranks via `MPI_Allgather`.
//   The lowest measured tier seeds `gamma_stage = clamp(0.5 * g_min, 1e-12, 5e-8)`
//   and resets the online Kalman estimator; subtracting `gamma_stage` isolates
//   `gamma_wire[d]`, and unpopulated outer tiers extrapolate by CRUX weight ratios.
//
// Algorithm Steps:
//   Step 1: Allocate 1 MiB send/recv slabs (device-backed if GPU active) and start
//           the calibration budget timer.
//   Step 2: Iterate tiers d = 1..5 with symmetric MPI_Allreduce(MAX) budget abort.
//   Step 3: Build deterministic disjoint partner pairs and execute synchronized
//           latency/bandwidth exchanges.
//   Step 4: Decompose gamma_stage vs. gamma_wire[d], extrapolate outer tiers, and
//           enforce monotonicity.
//
// MPI / OpenMP / GPU Residency:
//   Collective over world(); all ranks execute identical tier iterations and budget
//   checks to prevent mismatched collectives. Single-threaded; returns after
//   monotonicity clamping if `!allow_mpi_pingpong`, `num_ranks <= 1`, or no MPI.
void CalibrateTopologyTiers(const TopologyInfo &topo, TierCommModel &model,
                            bool allow_mpi_pingpong) {
  if (!allow_mpi_pingpong || topo.num_ranks <= 1) {
    if (topo.gpu_active && !enzo::target::unified_memory_compiled() && !model.calibrated) {
      // Discrete GPU cross-rank phases pay GPU pack/unpack launch + PCIe D2H/H2D
      // staging + MPI latency (~150-250 us/phase, ~4 GB/s round-trip PCIe).
      model.alpha_sec = {0.0, 1.5e-4, 2.0e-4, 2.5e-4, 3.0e-4, 3.5e-4};
      model.gamma_stage_sec_per_byte = 2.5e-10;
    }
    EnforceTierModelMonotonicity(model);
    return;
  }

#ifdef USE_MPI
  auto &mpi_topo = enzo::mpi::Topology::ensure_initialized();
  const int my_rank = mpi_topo.world_rank();
  const int P = topo.num_ranks;
  MPI_Comm world = mpi_topo.world();

  constexpr std::size_t kSmallBytes = 64;
  constexpr std::size_t kLargeBytes = 262144;  // 256 KiB saturates high-speed links within budget
  constexpr double kCalibrationBudgetSec = 0.050;
  constexpr int kMaxPairsPerNodeInterNode = 4;  // bounded representative pairs per node pair

  // Step 1: Allocate 256 KiB slabs (device-backed when GPU active) and start timer.
  const double calib_t0 = ReturnWallTime();
  const bool use_dev_slab = topo.gpu_active;

  enzo::mpi::SendRecvSlabPair<std::uint8_t> send_buf(kLargeBytes, use_dev_slab);
  enzo::mpi::SendRecvSlabPair<std::uint8_t> recv_buf(kLargeBytes, use_dev_slab);
  if (send_buf.host_ptr() != nullptr) {
    std::memset(send_buf.host_ptr(), 0x5A, kLargeBytes);
  }
  send_buf.sync_h2d(0);

  double measured_gamma_total[kNumCommTiers] = {};
  bool tier_measured[kNumCommTiers] = {};

  for (int d = 1; d < kNumCommTiers; ++d) {
    // Step 2: Check elapsed budget symmetrically so no rank skips a collective early.
    int over_budget = ((ReturnWallTime() - calib_t0) >= kCalibrationBudgetSec) ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &over_budget, 1, MPI_INT, MPI_MAX, world);
    if (over_budget != 0) {
      break;
    }

    // Step 3: Build deterministic disjoint partner map across representative ranks for tier d.
    // Bounded representative pairs per node pair avoid cold-QP storms across many ranks
    // while capturing realistic per-tier latency and bandwidth.
    std::vector<int> partner(static_cast<std::size_t>(P), -1);
    int pair_count = 0;

    if (d <= 2) {
      for (int nid = 0; nid < topo.num_nodes; ++nid) {
        const int rb = topo.node_rank_offsets[static_cast<std::size_t>(nid)];
        const int re = topo.node_rank_offsets[static_cast<std::size_t>(nid) + 1u];
        int node_pairs = 0;
        for (int i = rb; i < re && node_pairs < kMaxPairsPerNodeInterNode; ++i) {
          const int ru = topo.node_ranks[static_cast<std::size_t>(i)];
          if (partner[static_cast<std::size_t>(ru)] >= 0) {
            continue;
          }
          for (int j = i + 1; j < re; ++j) {
            const int rv = topo.node_ranks[static_cast<std::size_t>(j)];
            if (partner[static_cast<std::size_t>(rv)] < 0 &&
                RankPairTierDistance(topo, ru, rv) == d) {
              partner[static_cast<std::size_t>(ru)] = rv;
              partner[static_cast<std::size_t>(rv)] = ru;
              ++pair_count;
              ++node_pairs;
              break;
            }
          }
        }
      }
    } else {
      // Pair distinct nodes whose representative ranks lie at exact tier distance d.
      std::vector<std::uint8_t> node_used(static_cast<std::size_t>(topo.num_nodes), 0);
      for (int na = 0; na < topo.num_nodes; ++na) {
        if (node_used[static_cast<std::size_t>(na)] != 0) {
          continue;
        }
        const int rba = topo.node_rank_offsets[static_cast<std::size_t>(na)];
        const int rea = topo.node_rank_offsets[static_cast<std::size_t>(na) + 1u];
        if (rea <= rba) {
          continue;
        }
        const int rep_a = topo.node_ranks[static_cast<std::size_t>(rba)];
        for (int nb = na + 1; nb < topo.num_nodes; ++nb) {
          if (node_used[static_cast<std::size_t>(nb)] != 0) {
            continue;
          }
          const int rbb = topo.node_rank_offsets[static_cast<std::size_t>(nb)];
          const int reb = topo.node_rank_offsets[static_cast<std::size_t>(nb) + 1u];
          if (reb <= rbb) {
            continue;
          }
          const int rep_b = topo.node_ranks[static_cast<std::size_t>(rbb)];
          if (RankPairTierDistance(topo, rep_a, rep_b) == d) {
            node_used[static_cast<std::size_t>(na)] = 1;
            node_used[static_cast<std::size_t>(nb)] = 1;
            // Match corresponding local ranks up to the bounded representative pair cap.
            const int n_pair = std::min({rea - rba, reb - rbb, kMaxPairsPerNodeInterNode});
            for (int k = 0; k < n_pair; ++k) {
              const int ru =
                  topo.node_ranks[static_cast<std::size_t>(rba) + static_cast<std::size_t>(k)];
              const int rv =
                  topo.node_ranks[static_cast<std::size_t>(rbb) + static_cast<std::size_t>(k)];
              partner[static_cast<std::size_t>(ru)] = rv;
              partner[static_cast<std::size_t>(rv)] = ru;
              ++pair_count;
            }
            break;
          }
        }
      }
    }

    if (pair_count == 0) {
      continue;
    }

    // Barrier-synchronized probe returns max per-iteration time across all ranks.
    const int peer = partner[static_cast<std::size_t>(my_rank)];
    auto run_concurrent_exchange = [&](std::size_t nbytes, int n_warmup, int n_timed) -> double {
      for (int it = 0; it < n_warmup; ++it) {
        if (peer >= 0) {
          MPI_Request reqs[2] = {MPI_REQUEST_NULL, MPI_REQUEST_NULL};
          MPI_Irecv(recv_buf.mpi_ptr(), static_cast<int>(nbytes), MPI_BYTE, peer,
                    enzo::mpi::Tag::kTopologyCalibrate, world, &reqs[0]);
          MPI_Isend(send_buf.mpi_ptr(), static_cast<int>(nbytes), MPI_BYTE, peer,
                    enzo::mpi::Tag::kTopologyCalibrate, world, &reqs[1]);
          MPI_Waitall(2, reqs, MPI_STATUSES_IGNORE);
        }
      }
      MPI_Barrier(world);
      // Include H2D/D2H staging inside the timed window when device slabs are active.
      double local_dt = -1.0;
      if (peer >= 0) {
        const int ns = std::max(1, n_timed);
        std::vector<double> samples(static_cast<std::size_t>(ns), 0.0);
        for (int it = 0; it < ns; ++it) {
          const double t0 = ReturnWallTime();
          MPI_Request reqs[2] = {MPI_REQUEST_NULL, MPI_REQUEST_NULL};
          send_buf.sync_h2d(0);
          MPI_Irecv(recv_buf.mpi_ptr(), static_cast<int>(nbytes), MPI_BYTE, peer,
                    enzo::mpi::Tag::kTopologyCalibrate, world, &reqs[0]);
          MPI_Isend(send_buf.mpi_ptr(), static_cast<int>(nbytes), MPI_BYTE, peer,
                    enzo::mpi::Tag::kTopologyCalibrate, world, &reqs[1]);
          MPI_Waitall(2, reqs, MPI_STATUSES_IGNORE);
          recv_buf.sync_d2h(0);
          samples[static_cast<std::size_t>(it)] = std::max(0.0, ReturnWallTime() - t0);
        }
        std::sort(samples.begin(), samples.end());
        // Lower-tertile per pair rejects OS scheduling spikes cleanly.
        local_dt = samples[static_cast<std::size_t>(ns / 3)];
      }
      std::vector<double> all_dts(static_cast<std::size_t>(P), -1.0);
      MPI_Allgather(&local_dt, 1, MPI_DOUBLE, all_dts.data(), 1, MPI_DOUBLE, world);
      std::vector<double> valid_dts;
      valid_dts.reserve(static_cast<std::size_t>(pair_count) * 2u);
      for (double v : all_dts) {
        if (v > 0.0 && std::isfinite(v)) {
          valid_dts.push_back(v);
        }
      }
      if (valid_dts.empty()) {
        return 0.0;
      }
      std::sort(valid_dts.begin(), valid_dts.end());
      // Deterministic global median across participating ranks (never raw MPI_MAX).
      return valid_dts[valid_dts.size() / 2u];
    };

    // Isolate 256 KiB transfer slope by subtracting the 64 B latency intercept.
    const double lat_sec = run_concurrent_exchange(kSmallBytes, /*n_warmup=*/6, /*n_timed=*/9);
    const double bw_sec = run_concurrent_exchange(kLargeBytes, /*n_warmup=*/4, /*n_timed=*/7);

    if (lat_sec > 0.0 && bw_sec > 0.0) {
      // Sanity-clamp latency to [0.1 us, 2 ms] and inverse-BW to [2e-12, 5e-9] s/B (>= 200 MB/s).
      model.alpha_sec[static_cast<std::size_t>(d)] = std::clamp(lat_sec, 1.0e-7, 2.0e-3);
      const double net_bw_sec = std::max(0.0, bw_sec - lat_sec);
      measured_gamma_total[d] =
          std::clamp(net_bw_sec / static_cast<double>(kLargeBytes), 2.0e-12, 5.0e-9);
      tier_measured[d] = true;
    }
  }

  // Step 4: Decompose gamma_d = gamma_stage + gamma_wire[d] so unpopulated outer tiers
  // scale smoothly and online local staging updates never violate wire monotonicity.
  int min_measured_tier = -1;
  for (int d = 1; d < kNumCommTiers; ++d) {
    if (tier_measured[d]) {
      min_measured_tier = d;
      break;
    }
  }
  if (min_measured_tier > 0) {
    const double g_min = measured_gamma_total[min_measured_tier];
    model.gamma_stage_sec_per_byte = std::clamp(0.5 * g_min, 1.0e-12, 5.0e-8);
    ResetLocalStagingEstimator(model.gamma_stage_sec_per_byte);

    // Subtract shared staging slope; extrapolate unpopulated outer tiers by CRUX ratio.
    for (int d = 1; d < kNumCommTiers; ++d) {
      if (tier_measured[d]) {
        model.gamma_wire_sec_per_byte[static_cast<std::size_t>(d)] =
            std::max(0.0, measured_gamma_total[d] - model.gamma_stage_sec_per_byte);
      } else if (d > min_measured_tier) {
        const double ratio =
            kCruxTierDistanceWeights[static_cast<std::size_t>(d)] /
            std::max(1.0, kCruxTierDistanceWeights[static_cast<std::size_t>(min_measured_tier)]);
        model.gamma_wire_sec_per_byte[static_cast<std::size_t>(d)] =
            std::max(model.gamma_wire_sec_per_byte[static_cast<std::size_t>(d - 1)],
                     (g_min - model.gamma_stage_sec_per_byte) * ratio);
        model.alpha_sec[static_cast<std::size_t>(d)] =
            std::max(model.alpha_sec[static_cast<std::size_t>(d - 1)],
                     model.alpha_sec[static_cast<std::size_t>(min_measured_tier)] * ratio);
      }
    }
    model.calibrated = true;
    model.deterministic = false;
  }
#endif  // USE_MPI

  EnforceTierModelMonotonicity(model);
}

void ResetLocalStagingEstimator(double prior_gamma_sec_per_byte) noexcept {
  LocalStagingKalmanState &st = staging_kalman_state();
  std::lock_guard<std::mutex> lock(st.mtx);
  st.gamma_hat = std::clamp(prior_gamma_sec_per_byte, 1.0e-12, 1.0e-7);
  st.P_var = st.gamma_hat * st.gamma_hat;
}

// Updates the thread-safe 1D Kalman estimate of local staging inverse bandwidth
// (`gamma_hat` in s/byte) from a transfer of `bytes` taking `elapsed_sec`. Ignores
// samples < 64 KiB, non-finite times, or rates outside [5e-13, 1e-6] s/byte.
void RecordLocalStagingSample(std::size_t bytes, double elapsed_sec) noexcept {
  if (bytes < 65536u || !(elapsed_sec > 0.0) || !std::isfinite(elapsed_sec)) {
    return;
  }
  const double obs_gamma = elapsed_sec / static_cast<double>(bytes);
  if (!(obs_gamma >= 5.0e-13 && obs_gamma <= 1.0e-6)) {
    return;
  }
  LocalStagingKalmanState &st = staging_kalman_state();
  std::lock_guard<std::mutex> lock(st.mtx);
  const double q_proc = 0.02 * st.gamma_hat * st.gamma_hat;
  const double r_meas = 0.25 * st.gamma_hat * st.gamma_hat;
  const double p_pred = st.P_var + q_proc;
  const double gain = p_pred / (p_pred + r_meas);
  // Clamp single-sample innovation to 4x current estimate so OS jitter cannot spike gamma_stage.
  const double clamped_obs = std::clamp(obs_gamma, 0.25 * st.gamma_hat, 4.0 * st.gamma_hat);
  st.gamma_hat = std::clamp(st.gamma_hat + gain * (clamped_obs - st.gamma_hat), 1.0e-12, 1.0e-7);
  st.P_var = (1.0 - gain) * p_pred;
}

double GetLocalStagingGammaSecPerByte() noexcept {
  LocalStagingKalmanState &st = staging_kalman_state();
  std::lock_guard<std::mutex> lock(st.mtx);
  return st.gamma_hat;
}

void ApplyTierCommStagingRates(TierCommModel &model, const double *all_g, int count) {
  if (model.deterministic || all_g == nullptr || count <= 0) {
    return;
  }
  double glob_g = all_g[0];
  if (count > 1) {
    std::vector<double> sorted_g(all_g, all_g + count);
    std::sort(sorted_g.begin(), sorted_g.end());
    glob_g = sorted_g[static_cast<std::size_t>(count / 2)];
  }
  model.gamma_stage_sec_per_byte = std::clamp(glob_g, 1.0e-12, 5.0e-9);
  EnforceTierModelMonotonicity(model);
}

// Synchronizes `model.gamma_stage_sec_per_byte` (s/byte) across world() using the
// `MPI_Allgather` global median (rejecting single-rank OS stalls), clamps to
// [1e-12, 5e-9], and re-enforces tier monotonicity. No-op when `model.deterministic` is true.
void SyncTierCommStagingRate(TierCommModel &model) {
  if (model.deterministic) {
    return;
  }
  double loc_g = GetLocalStagingGammaSecPerByte();
#ifdef USE_MPI
  auto &mpi_topo = enzo::mpi::Topology::ensure_initialized();
  const int P = mpi_topo.world_size();
  if (P > 1) {
    std::vector<double> all_g(static_cast<std::size_t>(P), loc_g);
    MPI_Allgather(&loc_g, 1, MPI_DOUBLE, all_g.data(), 1, MPI_DOUBLE, mpi_topo.world());
    ApplyTierCommStagingRates(model, all_g.data(), P);
    return;
  }
#endif
  ApplyTierCommStagingRates(model, &loc_g, 1);
}

}  // namespace enzo::topo
