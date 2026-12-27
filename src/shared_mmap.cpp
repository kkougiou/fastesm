#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#undef ERROR
#undef Realloc
#undef Free
#else
#include <errno.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

#include <Rcpp.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

using namespace Rcpp;

// =============================================================================
// Cross-Platform Read-Only tempdir()-Backed SharedMmapMatrix
// - Housed strictly inside fastesm (ZERO LinkingTo: fastnulls, ZERO shm_open()).
// - Win32: CreateFileW with FILE_FLAG_DELETE_ON_CLOSE + FILE_SHARE_READ|WRITE|DELETE,
//          dwAllocationGranularity (64 KB) header alignment, CreateFileMappingW(PAGE_READONLY),
//          MapViewOfFile(FILE_MAP_READ).
// - POSIX: open(O_CREAT|O_EXCL, 0600) + >=16 KB/page alignment + mmap(PROT_READ, MAP_SHARED).
// - Explicit process-local registries enable deterministic worker unmap barriers
//   BEFORE stopCluster() and master handle close + unlink() zero-leak cleanup!
// =============================================================================

namespace fesm_mmap {

static constexpr char     kMagic[8]     = {'F', 'E', 'S', 'M', 'M', 'A', 'P', '1'};
static constexpr uint32_t kFormatVer    = 1u;
static constexpr uint32_t kEndianTag    = 0x01020304u;

struct MmapFileHeader {
  char     magic[8];
  uint32_t version;
  uint32_t endian_tag;
  uint64_t nrow;
  uint64_t ncol;
  uint64_t data_offset;
  uint64_t payload_bytes;
  uint64_t reserved[2];
};

static_assert(sizeof(MmapFileHeader) == 64, "MmapFileHeader must be exactly 64 bytes.");

static inline uint64_t page_align_granularity() noexcept {
#ifdef _WIN32
  SYSTEM_INFO si;
  GetSystemInfo(&si);
  uint64_t g = static_cast<uint64_t>(si.dwAllocationGranularity);
  return (g >= 4096ULL) ? g : 65536ULL;
#else
  long ps = sysconf(_SC_PAGESIZE);
  uint64_t g = (ps > 0) ? static_cast<uint64_t>(ps) : 4096ULL;
  return (g < 16384ULL) ? 16384ULL : g;
#endif
}

#ifdef _WIN32
static std::wstring utf8_to_wide(const std::string& s) {
  if (s.empty()) return std::wstring();
  int needed = MultiByteToWideChar(CP_UTF8, 0, s.c_str(), -1, nullptr, 0);
  if (needed <= 0) {
    stop("Failed to convert UTF-8 path to UTF-16 for SharedMmapMatrix.");
  }
  std::wstring out(static_cast<std::size_t>(needed - 1), L'\0');
  MultiByteToWideChar(CP_UTF8, 0, s.c_str(), -1, &out[0], needed);
  return out;
}

static void write_all_win32(HANDLE hFile, const void* buf, uint64_t total_bytes) {
  const uint8_t* ptr = static_cast<const uint8_t*>(buf);
  uint64_t rem = total_bytes;
  constexpr uint64_t kChunk = 32ULL * 1024ULL * 1024ULL;
  while (rem > 0) {
    DWORD to_write = static_cast<DWORD>(std::min<uint64_t>(rem, kChunk));
    DWORD written = 0;
    if (!WriteFile(hFile, ptr, to_write, &written, nullptr) || written != to_write) {
      stop("SharedMmapMatrix WriteFile failed (Win32 error %lu).",
           static_cast<unsigned long>(GetLastError()));
    }
    ptr += written;
    rem -= written;
  }
}
#else
static void write_all_posix(int fd, const void* buf, uint64_t total_bytes) {
  const uint8_t* ptr = static_cast<const uint8_t*>(buf);
  uint64_t rem = total_bytes;
  while (rem > 0) {
    ssize_t w = ::write(fd, ptr, static_cast<std::size_t>(std::min<uint64_t>(rem, 32ULL * 1024ULL * 1024ULL)));
    if (w < 0) {
      if (errno == EINTR) continue;
      stop("SharedMmapMatrix write() failed (errno %d).", errno);
    }
    if (w == 0) stop("SharedMmapMatrix write() returned 0 bytes.");
    ptr += w;
    rem -= static_cast<uint64_t>(w);
  }
}
#endif

struct MasterOwnerHandle {
  std::string path;
  uint64_t total_bytes = 0;
#ifdef _WIN32
  HANDLE hFile = INVALID_HANDLE_VALUE;
#else
  int fd = -1;
#endif

  void close_now() noexcept {
#ifdef _WIN32
    if (hFile != INVALID_HANDLE_VALUE) {
      CloseHandle(hFile);
      hFile = INVALID_HANDLE_VALUE;
    }
#else
    // A valid descriptor is the ownership acquired by exclusive open.
    if (fd >= 0) {
      const int owned_fd = fd;
      fd = -1;
      ::unlink(path.c_str());
      ::close(owned_fd);
    }
#endif
  }

  ~MasterOwnerHandle() {
    close_now();
  }
};

struct MappedView {
  std::string map_id;
  std::string path;
  uint64_t nrow = 0;
  uint64_t ncol = 0;
  uint64_t data_offset = 0;
  uint64_t payload_bytes = 0;
  uint64_t total_bytes = 0;
  const uint8_t* base_addr = nullptr;
  const double* data_ptr = nullptr;
#ifdef _WIN32
  HANDLE hFile = INVALID_HANDLE_VALUE;
  HANDLE hMap  = nullptr;
#endif

  void unmap_now() noexcept {
#ifdef _WIN32
    if (base_addr != nullptr) {
      UnmapViewOfFile(static_cast<LPCVOID>(base_addr));
      base_addr = nullptr;
      data_ptr  = nullptr;
    }
    if (hMap != nullptr) {
      CloseHandle(hMap);
      hMap = nullptr;
    }
    if (hFile != INVALID_HANDLE_VALUE) {
      CloseHandle(hFile);
      hFile = INVALID_HANDLE_VALUE;
    }
#else
    if (base_addr != nullptr && total_bytes > 0) {
      ::munmap(const_cast<uint8_t*>(base_addr), static_cast<std::size_t>(total_bytes));
      base_addr = nullptr;
      data_ptr  = nullptr;
    }
#endif
  }

  ~MappedView() {
    unmap_now();
  }
};

struct MmapRegistry {
  std::unordered_map<std::string, std::unique_ptr<MasterOwnerHandle>> masters;
  std::unordered_map<std::string, std::shared_ptr<MappedView>> views;
  uint64_t seq = 0;

  ~MmapRegistry() {
    for (auto& kv : views) {
      if (kv.second) kv.second->unmap_now();
    }
    views.clear();
    for (auto& kv : masters) {
      if (kv.second) kv.second->close_now();
    }
    masters.clear();
  }
};

static MmapRegistry& registry() {
  static MmapRegistry reg;
  return reg;
}

struct MmapViewHandle {
  std::shared_ptr<MappedView> view;
};

static inline std::shared_ptr<MappedView> extract_valid_view(SEXP xptr) {
  if (TYPEOF(xptr) != EXTPTRSXP || R_ExternalPtrAddr(xptr) == nullptr) {
    stop("Invalid or closed SharedMmapMatrix external pointer.");
  }
  if (R_ExternalPtrTag(xptr) != Rf_install("fastesm_shared_mmap_v1")) {
    stop("External pointer is not a fastesm SharedMmapMatrix handle.");
  }
  auto* holder = static_cast<MmapViewHandle*>(R_ExternalPtrAddr(xptr));
  if (!holder || !holder->view || holder->view->data_ptr == nullptr) {
    stop("SharedMmapMatrix view has already been unmapped.");
  }
  return holder->view;
}

}  // namespace fesm_mmap

// [[Rcpp::export(rng = false)]]
List mmap_matrix_create_cpp(const NumericMatrix& mat, const std::string& path) {
  if (path.empty()) stop("`path` must be a non-empty file path.");
  if (mat.nrow() <= 0 || mat.ncol() <= 0) {
    stop("SharedMmapMatrix requires positive matrix dimensions (nrow > 0 and ncol > 0).");
  }
  const uint64_t nr = static_cast<uint64_t>(mat.nrow());
  const uint64_t nc = static_cast<uint64_t>(mat.ncol());
  constexpr uint64_t kMaxU64 = std::numeric_limits<uint64_t>::max();
  constexpr uint64_t kMaxRLen =
#ifdef LONG_VECTOR_SUPPORT
    static_cast<uint64_t>(R_XLEN_T_MAX);
#else
    static_cast<uint64_t>(std::numeric_limits<int>::max());
#endif
  if (nr > kMaxU64 / nc) {
    stop("Matrix dimension product overflows 64-bit integer.");
  }
  const uint64_t n_elem = nr * nc;
  if (n_elem > kMaxRLen || n_elem > kMaxU64 / static_cast<uint64_t>(sizeof(double))) {
    stop("Matrix size exceeds representable R matrix or 64-bit byte limit.");
  }
  const uint64_t payload_bytes = n_elem * static_cast<uint64_t>(sizeof(double));
  const uint64_t data_offset   = fesm_mmap::page_align_granularity();
  if (payload_bytes > kMaxU64 - data_offset) {
    stop("Matrix total file size exceeds 64-bit limit.");
  }
  const uint64_t total_bytes   = data_offset + payload_bytes;

  fesm_mmap::MmapFileHeader hdr;
  std::memset(&hdr, 0, sizeof(hdr));
  std::memcpy(hdr.magic, fesm_mmap::kMagic, sizeof(hdr.magic));
  hdr.version       = fesm_mmap::kFormatVer;
  hdr.endian_tag    = fesm_mmap::kEndianTag;
  hdr.nrow          = nr;
  hdr.ncol          = nc;
  hdr.data_offset   = data_offset;
  hdr.payload_bytes = payload_bytes;

  std::vector<uint8_t> pad(static_cast<std::size_t>(data_offset - sizeof(hdr)), 0u);
  auto owner = std::make_unique<fesm_mmap::MasterOwnerHandle>();
  owner->path = path;
  owner->total_bytes = total_bytes;

#ifdef _WIN32
  std::wstring wpath = fesm_mmap::utf8_to_wide(path);
  HANDLE hFile = CreateFileW(
    wpath.c_str(),
    GENERIC_READ | GENERIC_WRITE,
    FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
    nullptr,
    CREATE_NEW,
    FILE_ATTRIBUTE_TEMPORARY | FILE_FLAG_DELETE_ON_CLOSE,
    nullptr
  );
  if (hFile == INVALID_HANDLE_VALUE) {
    stop("SharedMmapMatrix CreateFileW failed for '%s' (Win32 error %lu).",
         path.c_str(), static_cast<unsigned long>(GetLastError()));
  }
  owner->hFile = hFile;
  fesm_mmap::write_all_win32(hFile, &hdr, sizeof(hdr));
  if (!pad.empty()) {
    fesm_mmap::write_all_win32(hFile, pad.data(), static_cast<uint64_t>(pad.size()));
  }
  if (payload_bytes > 0) {
    fesm_mmap::write_all_win32(hFile, REAL(mat), payload_bytes);
  }
  if (!FlushFileBuffers(hFile)) {
    stop("SharedMmapMatrix FlushFileBuffers failed (Win32 error %lu).",
         static_cast<unsigned long>(GetLastError()));
  }
#else
  int fd = ::open(path.c_str(), O_RDWR | O_CREAT | O_EXCL, 0600);
  if (fd < 0) {
    stop("SharedMmapMatrix open() failed for '%s' (errno %d).", path.c_str(), errno);
  }
  owner->fd = fd;
  fesm_mmap::write_all_posix(fd, &hdr, sizeof(hdr));
  if (!pad.empty()) {
    fesm_mmap::write_all_posix(fd, pad.data(), static_cast<uint64_t>(pad.size()));
  }
  if (payload_bytes > 0) {
    fesm_mmap::write_all_posix(fd, REAL(mat), payload_bytes);
  }
  if (::fsync(fd) != 0) {
    stop("SharedMmapMatrix fsync() failed (errno %d).", errno);
  }
#endif

  auto& reg = fesm_mmap::registry();
  const uint64_t id_num = ++reg.seq;
  const std::string map_id = "fesm_mmap_" + std::to_string(id_num);
  reg.masters[map_id] = std::move(owner);

  return List::create(
    Named("map_id")      = map_id,
    Named("path")        = path,
    Named("nrow")        = static_cast<int>(nr),
    Named("ncol")        = static_cast<int>(nc),
    Named("bytes")       = static_cast<double>(payload_bytes),
    Named("total_bytes") = static_cast<double>(total_bytes)
  );
}

// [[Rcpp::export(rng = false)]]
SEXP mmap_matrix_open_cpp(const std::string& map_id, const std::string& path) {
  if (map_id.empty() || path.empty()) {
    stop("`map_id` and `path` must be non-empty strings.");
  }
  auto& reg = fesm_mmap::registry();
  auto it = reg.views.find(map_id);
  if (it != reg.views.end() && it->second && it->second->data_ptr != nullptr && it->second->path == path) {
    auto* holder = new fesm_mmap::MmapViewHandle{it->second};
    return Rcpp::XPtr<fesm_mmap::MmapViewHandle>(holder, true, Rf_install("fastesm_shared_mmap_v1"));
  }

  auto view = std::make_shared<fesm_mmap::MappedView>();
  view->map_id = map_id;
  view->path   = path;

#ifdef _WIN32
  std::wstring wpath = fesm_mmap::utf8_to_wide(path);
  HANDLE hFile = CreateFileW(
    wpath.c_str(),
    GENERIC_READ,
    FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
    nullptr,
    OPEN_EXISTING,
    FILE_ATTRIBUTE_NORMAL,
    nullptr
  );
  if (hFile == INVALID_HANDLE_VALUE) {
    stop("SharedMmapMatrix worker CreateFileW failed for '%s' (Win32 error %lu).",
         path.c_str(), static_cast<unsigned long>(GetLastError()));
  }
  view->hFile = hFile;

  LARGE_INTEGER fsz;
  if (!GetFileSizeEx(hFile, &fsz) || fsz.QuadPart < static_cast<LONGLONG>(sizeof(fesm_mmap::MmapFileHeader))) {
    stop("SharedMmapMatrix backing file is truncated or unreadable.");
  }
  view->total_bytes = static_cast<uint64_t>(fsz.QuadPart);

  HANDLE hMap = CreateFileMappingW(hFile, nullptr, PAGE_READONLY, 0, 0, nullptr);
  if (hMap == nullptr) {
    stop("SharedMmapMatrix CreateFileMappingW failed (Win32 error %lu).",
         static_cast<unsigned long>(GetLastError()));
  }
  view->hMap = hMap;

  void* addr = MapViewOfFile(hMap, FILE_MAP_READ, 0, 0, 0);
  if (addr == nullptr) {
    stop("SharedMmapMatrix MapViewOfFile failed (Win32 error %lu).",
         static_cast<unsigned long>(GetLastError()));
  }
  view->base_addr = static_cast<const uint8_t*>(addr);
#else
  int fd = ::open(path.c_str(), O_RDONLY);
  if (fd < 0) {
    stop("SharedMmapMatrix worker open() failed for '%s' (errno %d).", path.c_str(), errno);
  }
  struct stat st;
  if (::fstat(fd, &st) != 0 || st.st_size < static_cast<off_t>(sizeof(fesm_mmap::MmapFileHeader))) {
    ::close(fd);
    stop("SharedMmapMatrix backing file is truncated or unreadable.");
  }
  view->total_bytes = static_cast<uint64_t>(st.st_size);
  void* addr = ::mmap(nullptr, static_cast<std::size_t>(view->total_bytes), PROT_READ, MAP_SHARED, fd, 0);
  ::close(fd);
  if (addr == MAP_FAILED) {
    stop("SharedMmapMatrix mmap() failed (errno %d).", errno);
  }
  view->base_addr = static_cast<const uint8_t*>(addr);
#endif

  fesm_mmap::MmapFileHeader hdr;
  std::memcpy(&hdr, view->base_addr, sizeof(hdr));
  if (std::memcmp(hdr.magic, fesm_mmap::kMagic, sizeof(hdr.magic)) != 0 ||
      hdr.version != fesm_mmap::kFormatVer ||
      hdr.endian_tag != fesm_mmap::kEndianTag) {
    view->unmap_now();
    stop("SharedMmapMatrix header magic/version/endian validation failed.");
  }
  constexpr uint64_t kMaxInt = static_cast<uint64_t>(std::numeric_limits<int>::max());
  constexpr uint64_t kMaxU64 = std::numeric_limits<uint64_t>::max();
  constexpr uint64_t kMaxRLen =
#ifdef LONG_VECTOR_SUPPORT
    static_cast<uint64_t>(R_XLEN_T_MAX);
#else
    kMaxInt;
#endif
  if (hdr.nrow == 0 || hdr.ncol == 0 || hdr.nrow > kMaxInt || hdr.ncol > kMaxInt) {
    view->unmap_now();
    stop("SharedMmapMatrix header dimensions out of valid 32-bit R integer range.");
  }
  if (hdr.nrow > kMaxU64 / hdr.ncol) {
    view->unmap_now();
    stop("SharedMmapMatrix header dimension product overflows 64-bit integer.");
  }
  const uint64_t n_elem = hdr.nrow * hdr.ncol;
  if (n_elem > kMaxRLen || n_elem > kMaxU64 / static_cast<uint64_t>(sizeof(double))) {
    view->unmap_now();
    stop("SharedMmapMatrix header element count exceeds representable R matrix or 64-bit byte limit.");
  }
  const uint64_t expected_payload = n_elem * static_cast<uint64_t>(sizeof(double));
  if (hdr.data_offset < sizeof(hdr) || (hdr.data_offset % alignof(double)) != 0 ||
      hdr.data_offset > view->total_bytes ||
      hdr.payload_bytes > view->total_bytes - hdr.data_offset ||
      hdr.payload_bytes != expected_payload) {
    view->unmap_now();
    stop("SharedMmapMatrix header payload bounds validation failed.");
  }

  view->nrow          = hdr.nrow;
  view->ncol          = hdr.ncol;
  view->data_offset   = hdr.data_offset;
  view->payload_bytes = hdr.payload_bytes;
  view->data_ptr      = reinterpret_cast<const double*>(view->base_addr + hdr.data_offset);

  reg.views[map_id] = view;
  auto* holder = new fesm_mmap::MmapViewHandle{view};
  return Rcpp::XPtr<fesm_mmap::MmapViewHandle>(holder, true, Rf_install("fastesm_shared_mmap_v1"));
}

// [[Rcpp::export(rng = false)]]
IntegerVector mmap_matrix_dim_cpp(SEXP xptr) {
  auto view = fesm_mmap::extract_valid_view(xptr);
  constexpr uint64_t kMaxInt = static_cast<uint64_t>(std::numeric_limits<int>::max());
  if (view->nrow == 0 || view->ncol == 0 || view->nrow > kMaxInt || view->ncol > kMaxInt) {
    stop("SharedMmapMatrix view dimensions out of valid 32-bit R integer range.");
  }
  return IntegerVector::create(static_cast<int>(view->nrow), static_cast<int>(view->ncol));
}

// Contiguous block slice: rows [row_start_1b .. row_start_1b + n_rows - 1] across all columns
// [[Rcpp::export(rng = false)]]
NumericMatrix mmap_matrix_read_block_cpp(SEXP xptr, int row_start_1b, int n_rows) {
  auto view = fesm_mmap::extract_valid_view(xptr);
  constexpr uint64_t kMaxInt = static_cast<uint64_t>(std::numeric_limits<int>::max());
  if (view->nrow == 0 || view->ncol == 0 || view->nrow > kMaxInt || view->ncol > kMaxInt) {
    stop("SharedMmapMatrix view dimensions out of valid 32-bit R integer range.");
  }
  const int nr = static_cast<int>(view->nrow);
  const int nc = static_cast<int>(view->ncol);
  if (row_start_1b < 1 || n_rows < 0 ||
      static_cast<int64_t>(row_start_1b - 1) + static_cast<int64_t>(n_rows) > static_cast<int64_t>(nr)) {
    stop("SharedMmapMatrix block slice [%d, +%d) out of bounds for nrow=%d.",
         row_start_1b, n_rows, nr);
  }
  NumericMatrix out(n_rows, nc);
  if (n_rows == 0 || nc == 0) return out;
  double* dst = REAL(out);
  const double* src = view->data_ptr;
  const std::size_t off0 = static_cast<std::size_t>(row_start_1b - 1);
  const std::size_t nr_u = static_cast<std::size_t>(nr);
  const std::size_t nb_u = static_cast<std::size_t>(n_rows);
  for (int c = 0; c < nc; ++c) {
    std::memcpy(
      dst + static_cast<std::size_t>(c) * nb_u,
      src + static_cast<std::size_t>(c) * nr_u + off0,
      nb_u * sizeof(double)
    );
  }
  return out;
}

// Arbitrary 1-based row subset across all columns
// [[Rcpp::export(rng = false)]]
NumericMatrix mmap_matrix_read_rows_cpp(SEXP xptr, const IntegerVector& rows_1b) {
  auto view = fesm_mmap::extract_valid_view(xptr);
  constexpr uint64_t kMaxInt = static_cast<uint64_t>(std::numeric_limits<int>::max());
  constexpr uint64_t kMaxRLen =
#ifdef LONG_VECTOR_SUPPORT
    static_cast<uint64_t>(R_XLEN_T_MAX);
#else
    kMaxInt;
#endif
  if (view->nrow == 0 || view->ncol == 0 || view->nrow > kMaxInt || view->ncol > kMaxInt) {
    stop("SharedMmapMatrix view dimensions out of valid 32-bit R integer range.");
  }
  const int nr = static_cast<int>(view->nrow);
  const int nc = static_cast<int>(view->ncol);
  const int nq = rows_1b.size();
  if (static_cast<uint64_t>(nq) > kMaxRLen / static_cast<uint64_t>(nc)) {
    stop("SharedMmapMatrix row subset output exceeds representable R matrix length.");
  }
  const int* rp = INTEGER(rows_1b);
  for (int i = 0; i < nq; ++i) {
    if (rp[i] == NA_INTEGER || rp[i] < 1 || rp[i] > nr) {
      stop("SharedMmapMatrix row index %d out of bounds [1, %d].", rp[i], nr);
    }
  }
  NumericMatrix out(nq, nc);
  if (nq == 0 || nc == 0) return out;
  double* dst = REAL(out);
  const double* src = view->data_ptr;
  const std::size_t nr_u = static_cast<std::size_t>(nr);
  const std::size_t nq_u = static_cast<std::size_t>(nq);
  for (int c = 0; c < nc; ++c) {
    const double* scol = src + static_cast<std::size_t>(c) * nr_u;
    double* dcol       = dst + static_cast<std::size_t>(c) * nq_u;
    for (int i = 0; i < nq; ++i) {
      dcol[static_cast<std::size_t>(i)] = scol[static_cast<std::size_t>(rp[i] - 1)];
    }
  }
  return out;
}

// Arbitrary 1-based column subset across all rows
// [[Rcpp::export(rng = false)]]
NumericMatrix mmap_matrix_read_cols_cpp(SEXP xptr, const IntegerVector& cols_1b) {
  auto view = fesm_mmap::extract_valid_view(xptr);
  constexpr uint64_t kMaxInt = static_cast<uint64_t>(std::numeric_limits<int>::max());
  constexpr uint64_t kMaxRLen =
#ifdef LONG_VECTOR_SUPPORT
    static_cast<uint64_t>(R_XLEN_T_MAX);
#else
    kMaxInt;
#endif
  if (view->nrow == 0 || view->ncol == 0 || view->nrow > kMaxInt || view->ncol > kMaxInt) {
    stop("SharedMmapMatrix view dimensions out of valid 32-bit R integer range.");
  }
  const int nr = static_cast<int>(view->nrow);
  const int nc = static_cast<int>(view->ncol);
  const int k  = cols_1b.size();
  if (static_cast<uint64_t>(k) > kMaxRLen / static_cast<uint64_t>(nr)) {
    stop("SharedMmapMatrix column subset output exceeds representable R matrix length.");
  }
  const int* cp = INTEGER(cols_1b);
  for (int j = 0; j < k; ++j) {
    if (cp[j] == NA_INTEGER || cp[j] < 1 || cp[j] > nc) {
      stop("SharedMmapMatrix column index %d out of bounds [1, %d].", cp[j], nc);
    }
  }
  NumericMatrix out(nr, k);
  if (nr == 0 || k == 0) return out;
  double* dst = REAL(out);
  const double* src = view->data_ptr;
  const std::size_t nr_u = static_cast<std::size_t>(nr);
  for (int j = 0; j < k; ++j) {
    std::memcpy(
      dst + static_cast<std::size_t>(j) * nr_u,
      src + static_cast<std::size_t>(cp[j] - 1) * nr_u,
      nr_u * sizeof(double)
    );
  }
  return out;
}

// Deterministic worker-side unmap barrier (unmaps views BEFORE stopCluster() and master handle close)
// [[Rcpp::export(rng = false)]]
int mmap_matrix_unmap_cpp(const CharacterVector& map_ids) {
  auto& reg = fesm_mmap::registry();
  int unmapped = 0;
  if (map_ids.size() == 0) {
    for (auto& kv : reg.views) {
      if (kv.second) {
        kv.second->unmap_now();
        ++unmapped;
      }
    }
    reg.views.clear();
    return unmapped;
  }
  for (int i = 0; i < map_ids.size(); ++i) {
    if (STRING_ELT(map_ids, i) == NA_STRING) continue;
    const std::string key = as<std::string>(map_ids[i]);
    auto it = reg.views.find(key);
    if (it != reg.views.end()) {
      if (it->second) {
        it->second->unmap_now();
        ++unmapped;
      }
      reg.views.erase(it);
    }
  }
  return unmapped;
}

// Master-side close (triggers FILE_FLAG_DELETE_ON_CLOSE on Win32 and unlink on POSIX)
// [[Rcpp::export(rng = false)]]
int mmap_matrix_close_master_cpp(const CharacterVector& map_ids) {
  auto& reg = fesm_mmap::registry();
  int closed = 0;
  if (map_ids.size() == 0) {
    for (auto& kv : reg.masters) {
      if (kv.second) {
        kv.second->close_now();
        ++closed;
      }
    }
    reg.masters.clear();
    return closed;
  }
  for (int i = 0; i < map_ids.size(); ++i) {
    if (STRING_ELT(map_ids, i) == NA_STRING) continue;
    const std::string key = as<std::string>(map_ids[i]);
    auto it = reg.masters.find(key);
    if (it != reg.masters.end()) {
      if (it->second) {
        it->second->close_now();
        ++closed;
      }
      reg.masters.erase(it);
    }
  }
  return closed;
}

// Process-local diagnostic counters for deterministic leak & zero-duplication verification
// [[Rcpp::export(rng = false)]]
List mmap_matrix_stats_cpp() {
  const auto& reg = fesm_mmap::registry();
  double mapped_bytes = 0.0;
  int n_active_views = 0;
  for (const auto& kv : reg.views) {
    if (kv.second && kv.second->data_ptr != nullptr) {
      mapped_bytes += static_cast<double>(kv.second->payload_bytes);
      ++n_active_views;
    }
  }
  return List::create(
    Named("n_master_open")   = static_cast<int>(reg.masters.size()),
    Named("n_worker_mapped") = n_active_views,
    Named("mapped_bytes")    = mapped_bytes
  );
}
