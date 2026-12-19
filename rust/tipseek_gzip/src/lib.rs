use std::ffi::{c_char, c_int, c_uint, c_void, CString};
use std::io::{self, Read};
use std::path::Path;
use std::sync::OnceLock;

pub const READ_BUFFER_SIZE: usize = 1024 * 1024;

#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzread(file: *mut c_void, buffer: *mut c_void, length: u32) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
}

type GzOpenFn = unsafe extern "C" fn(*const c_char, *const c_char) -> *mut c_void;
type GzReadFn = unsafe extern "C" fn(*mut c_void, *mut c_void, u32) -> c_int;
type GzCloseFn = unsafe extern "C" fn(*mut c_void) -> c_int;
type GzBufferFn = unsafe extern "C" fn(*mut c_void, c_uint) -> c_int;

#[derive(Clone, Copy)]
struct Backend {
    open: GzOpenFn,
    read: GzReadFn,
    close: GzCloseFn,
    buffer: Option<GzBufferFn>,
    name: &'static str,
}

fn stock_zlib_backend() -> Backend {
    Backend {
        open: gzopen,
        read: gzread,
        close: gzclose,
        buffer: Some(gzbuffer),
        name: "system zlib",
    }
}

#[cfg(system_zlib_ng)]
extern "C" {
    fn zng_gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn zng_gzread(file: *mut c_void, buffer: *mut c_void, length: u32) -> c_int;
    fn zng_gzclose(file: *mut c_void) -> c_int;
    fn zng_gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
}

#[cfg(system_zlib_ng)]
fn build_detected_zlib_ng_backend() -> Option<Backend> {
    Some(Backend {
        open: zng_gzopen,
        read: zng_gzread,
        close: zng_gzclose,
        buffer: Some(zng_gzbuffer),
        name: "zlib-ng (build detected)",
    })
}

#[cfg(not(system_zlib_ng))]
fn build_detected_zlib_ng_backend() -> Option<Backend> {
    None
}

#[cfg(unix)]
/// Resolves a dynamic zlib-ng symbol to a caller-supplied function-pointer type.
///
/// # Safety
///
/// `handle` must be a live handle returned by `dlopen`, and `F` must exactly
/// match the ABI and signature exported for `symbol`. Callers keep the library
/// loaded for at least as long as they use the returned pointer.
unsafe fn dlsym_typed<F: Copy>(handle: *mut c_void, symbol: &str) -> Option<F> {
    let symbol = CString::new(symbol).ok()?;
    let pointer = libc::dlsym(handle, symbol.as_ptr());
    (!pointer.is_null()).then(|| std::mem::transmute_copy(&pointer))
}

#[cfg(unix)]
fn detect_zlib_ng() -> Option<Backend> {
    // macOS does not search Homebrew prefixes by default, so its usual
    // install locations are listed explicitly.
    for library in [
        "libz-ng.so.2",
        "libz-ng.so.1",
        "libz-ng.so",
        "libz-ng.2.dylib",
        "libz-ng.dylib",
        "/opt/homebrew/lib/libz-ng.2.dylib",
        "/usr/local/lib/libz-ng.2.dylib",
    ] {
        let library = CString::new(library).expect("static string contains no NUL");
        let handle = unsafe { libc::dlopen(library.as_ptr(), libc::RTLD_NOW | libc::RTLD_LOCAL) };
        if handle.is_null() {
            continue;
        }
        let resolved = unsafe {
            (
                dlsym_typed::<GzOpenFn>(handle, "zng_gzopen"),
                dlsym_typed::<GzReadFn>(handle, "zng_gzread"),
                dlsym_typed::<GzCloseFn>(handle, "zng_gzclose"),
                dlsym_typed::<GzBufferFn>(handle, "zng_gzbuffer"),
            )
        };
        if let (Some(open), Some(read), Some(close), Some(buffer)) = resolved {
            // Keep the dynamic library resident while its function pointers are used.
            return Some(Backend {
                open,
                read,
                close,
                buffer: Some(buffer),
                name: "zlib-ng",
            });
        }
        unsafe { libc::dlclose(handle) };
    }
    None
}

#[cfg(not(unix))]
fn detect_zlib_ng() -> Option<Backend> {
    None
}

#[cfg(isa_l)]
extern "C" {
    fn ts_isal_available() -> c_int;
    fn ts_isal_open(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn ts_isal_read(file: *mut c_void, buffer: *mut c_void, length: u32) -> c_int;
    fn ts_isal_close(file: *mut c_void) -> c_int;
}

static ZLIB_BACKEND: OnceLock<Backend> = OnceLock::new();

fn gzip_backend() -> Backend {
    *ZLIB_BACKEND.get_or_init(|| {
        #[cfg(isa_l)]
        if std::env::var_os("TIPSEEK_DISABLE_ISAL").is_none() {
            // OnceLock serializes symbol resolution before any streams open.
            if unsafe { ts_isal_available() } != 0 {
                return Backend {
                    open: ts_isal_open,
                    read: ts_isal_read,
                    close: ts_isal_close,
                    buffer: None,
                    name: "ISA-L",
                };
            }
        }
        build_detected_zlib_ng_backend()
            .or_else(detect_zlib_ng)
            .unwrap_or_else(stock_zlib_backend)
    })
}

/// Streaming gzip input. The backend is fixed before reading the first byte.
pub struct GzipReader {
    handle: *mut c_void,
    backend: Backend,
}

impl GzipReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        let backend = gzip_backend();
        let path = CString::new(path.as_os_str().as_encoded_bytes())
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "path contains a NUL byte"))?;
        let mode = CString::new("rb").expect("static string contains no NUL");
        let handle = unsafe { (backend.open)(path.as_ptr(), mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                "cannot open gzip file",
            ));
        }
        if let Some(buffer) = backend.buffer {
            unsafe { buffer(handle, READ_BUFFER_SIZE as c_uint) };
        }
        Ok(Self { handle, backend })
    }
}

impl Read for GzipReader {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        if buffer.is_empty() {
            return Ok(0);
        }
        let result = unsafe {
            (self.backend.read)(
                self.handle,
                buffer.as_mut_ptr().cast(),
                buffer.len().min(c_int::MAX as usize) as u32,
            )
        };
        if result < 0 {
            Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "gzip decompression failed",
            ))
        } else {
            Ok(result as usize)
        }
    }
}

impl Drop for GzipReader {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe { (self.backend.close)(self.handle) };
        }
    }
}

/// Backend selected for gzip files in this process, for profiling/logging.
pub fn gzip_backend_name() -> &'static str {
    gzip_backend().name
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::{write::GzEncoder, Compression};
    use std::io::Write;

    fn member(data: &[u8]) -> Vec<u8> {
        let mut gzip = GzEncoder::new(Vec::new(), Compression::fast());
        gzip.write_all(data).unwrap();
        gzip.finish().unwrap()
    }

    fn decode(bytes: &[u8], chunk: usize) -> io::Result<Vec<u8>> {
        let mut file = tempfile::NamedTempFile::new()?;
        file.write_all(bytes)?;
        let mut input = GzipReader::open(file.path())?;
        assert_eq!(input.read(&mut [])?, 0);
        let mut result = Vec::new();
        let mut buf = vec![0; chunk];
        loop {
            let n = input.read(&mut buf)?;
            if n == 0 {
                break;
            }
            result.extend_from_slice(&buf[..n]);
        }
        assert_eq!(input.read(&mut buf)?, 0);
        Ok(result)
    }

    #[test]
    fn backend_selection() {
        if let Ok(expected) = std::env::var("TIPSEEK_TEST_GZIP_BACKEND") {
            assert_eq!(gzip_backend_name(), expected);
        }
        if std::env::var_os("TIPSEEK_DISABLE_ISAL").is_some() {
            assert_ne!(gzip_backend_name(), "ISA-L");
        }
    }

    #[test]
    fn multiple_members_and_exact_output_boundaries() {
        let members = [member(b""), member(b"ACGT"), member(b""), member(b"TTAG")].concat();
        for chunk in [1, 3, 4, 8, 17] {
            assert_eq!(decode(&members, chunk).unwrap(), b"ACGTTTAG");
        }
        let mut broken = members;
        let crc = broken.len() - 8;
        broken[crc] ^= 1;
        assert_eq!(
            decode(&broken, 4).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
    }

    #[test]
    fn large_input_and_output_refills() {
        let mut state = 123456789u64;
        let data: Vec<u8> = (0..READ_BUFFER_SIZE + 256)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                (state >> 40) as u8
            })
            .collect();
        let bytes = [member(&data), member(&data)].concat();
        assert!(bytes.len() > READ_BUFFER_SIZE);
        assert_eq!(decode(&bytes, READ_BUFFER_SIZE).unwrap(), data.repeat(2));
    }

    #[test]
    fn isal_rejects_truncation_and_invalid_headers() {
        if gzip_backend_name() != "ISA-L" {
            return;
        }
        let mut bytes = member(&vec![b'A'; 65536]);
        for end in [0, 1, 9, bytes.len() - 8, bytes.len() - 1] {
            assert_eq!(
                decode(&bytes[..end], 113).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
        }
        bytes[0] = 0;
        assert!(decode(&bytes, 113).is_err());
    }
}
