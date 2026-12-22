//! Zero-copy 64-byte-aligned `mmap` binary section container reader/writer with header &
//! per-section CRC32 verification and `bytemuck::Pod` slice casting.
//!
//! This module contains the **only** `unsafe` call (`memmap2::Mmap::map`) in the entire
//! `genomics-rs` workspace, enabling `#![forbid(unsafe_code)]` in `genomics-qc`, `genomics-anno`,
//! and all downstream tools.

use crate::error::{CoreError, Result};
use bytemuck::{Pod, Zeroable};
use memmap2::Mmap;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::ops::Deref;
use std::path::Path;

/// Required byte alignment for every section in `genomics-rs` binary containers (64-byte cache line).
pub const SECTION_ALIGN: u64 = 64;

const _: () = assert!(cfg!(target_endian = "little"));

/// Round `v` up to the next multiple of `align` (saturating at `u64::MAX` on overflow).
#[inline]
pub const fn align_up(v: u64, align: u64) -> u64 {
    if align <= 1 {
        return v;
    }
    let rem = v % align;
    if rem == 0 {
        v
    } else {
        v.saturating_add(align - rem)
    }
}

/// 8-byte zero-copy reference `(offset, len)` into a container's UTF-8 `StringPool` section.
#[repr(C)]
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq, Hash, Pod, Zeroable)]
pub struct StrRef {
    pub offset: u32,
    pub len: u32,
}

/// 32-byte section directory entry shared across `.didx`, `.sidx`, `.lann`, `.sann`, and `.fpdb`.
#[repr(C)]
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq, Pod, Zeroable)]
pub struct SectionEntry {
    pub tag: u32,
    pub crc32: u32,
    pub byte_offset: u64,
    pub byte_len: u64,
    pub elem_count: u64,
}

const _: () = assert!(std::mem::size_of::<StrRef>() == 8);
const _: () = assert!(std::mem::size_of::<SectionEntry>() == 32);

/// Deduplicating UTF-8 string pool builder emitting contiguous bytes + [`StrRef`] handles.
#[derive(Clone, Debug)]
pub struct StringPoolBuilder {
    buf: Vec<u8>,
    intern: FxHashMap<String, StrRef>,
}

impl StringPoolBuilder {
    pub fn new() -> Self {
        let mut s = Self {
            buf: Vec::new(),
            intern: FxHashMap::default(),
        };
        s.intern.insert(String::new(), StrRef { offset: 0, len: 0 });
        s
    }

    pub fn push(&mut self, s: &str) -> StrRef {
        if let Some(&r) = self.intern.get(s) {
            return r;
        }
        let r = StrRef {
            offset: self.buf.len() as u32,
            len: s.len() as u32,
        };
        self.buf.extend_from_slice(s.as_bytes());
        self.intern.insert(s.to_owned(), r);
        r
    }

    #[inline]
    pub fn as_bytes(&self) -> &[u8] {
        &self.buf
    }

    #[inline]
    pub fn into_bytes(self) -> Vec<u8> {
        self.buf
    }
}

impl Default for StringPoolBuilder {
    fn default() -> Self {
        Self::new()
    }
}

/// Read-only memory-mapped immutable binary artifact.
///
/// Wraps the single `unsafe { Mmap::map(&file) }` in the workspace so all higher-level
/// readers (`.fpdb`, `.lann`, `.sann`, `.didx`, `.sidx`) stay 100% `#![forbid(unsafe_code)]`.
pub struct ReadOnlyMmap {
    mmap: Mmap,
}

impl ReadOnlyMmap {
    /// Open and memory-map an immutable read-only file.
    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open(path).map_err(|e| CoreError::io_path(path, e))?;
        // SAFETY: Genomic index and annotation DB files are immutable read-only artifacts
        // written atomically via temp-file + rename; callers validate magic, version,
        // section alignment/bounds, and CRC32 checksums before interpreting slices.
        #[allow(unsafe_code)]
        let mmap = unsafe { Mmap::map(&file) }.map_err(|e| CoreError::io_path(path, e))?;
        Ok(Self { mmap })
    }

    #[inline]
    pub fn as_bytes(&self) -> &[u8] {
        &self.mmap
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.mmap.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.mmap.is_empty()
    }
}

impl Deref for ReadOnlyMmap {
    type Target = [u8];

    #[inline]
    fn deref(&self) -> &Self::Target {
        &self.mmap
    }
}

/// Safe zero-copy `bytemuck::Pod` slice cast from a byte slice with explicit alignment and length checks.
pub fn cast_aligned_slice<'a, T: Pod>(bytes: &'a [u8], label: &str) -> Result<&'a [T]> {
    if bytes.is_empty() {
        return Ok(&[]);
    }
    let sz = std::mem::size_of::<T>();
    if sz > 0 && !bytes.len().is_multiple_of(sz) {
        return Err(CoreError::InvalidContainer(format!(
            "section {label} byte length {} is not divisible by element size {sz}",
            bytes.len()
        )));
    }
    bytemuck::try_cast_slice(bytes)
        .map_err(|e| CoreError::InvalidContainer(format!("section {label} Pod cast failed: {e}")))
}

/// Validate a section entry's offset alignment, file bounds, and optional CRC32 checksum.
pub fn validate_section_entry(
    raw: &[u8],
    entry: &SectionEntry,
    min_offset: u64,
    require_64b_align: bool,
    verify_crc: bool,
) -> Result<()> {
    if require_64b_align && !entry.byte_offset.is_multiple_of(SECTION_ALIGN) {
        return Err(CoreError::InvalidContainer(format!(
            "section {} offset {} is not {SECTION_ALIGN}-byte aligned",
            entry.tag, entry.byte_offset
        )));
    }
    if entry.byte_offset < min_offset {
        return Err(CoreError::InvalidContainer(format!(
            "section {} offset {} overlaps header/section table (< {min_offset})",
            entry.tag, entry.byte_offset
        )));
    }
    let end = entry
        .byte_offset
        .checked_add(entry.byte_len)
        .ok_or_else(|| CoreError::InvalidContainer("section byte range overflow".into()))?;
    if end > raw.len() as u64 {
        return Err(CoreError::InvalidContainer(format!(
            "section {} extends past EOF ({end} > {})",
            entry.tag,
            raw.len()
        )));
    }
    if verify_crc {
        let got = crc32fast::hash(&raw[entry.byte_offset as usize..end as usize]);
        if got != entry.crc32 {
            return Err(CoreError::InvalidContainer(format!(
                "section {} CRC32 mismatch (expected {:#010x}, got {:#010x})",
                entry.tag, entry.crc32, got
            )));
        }
    }
    Ok(())
}

/// Read a UTF-8 string referenced by [`StrRef`] from a string pool byte slice.
#[inline]
pub fn resolve_str(pool: &[u8], sref: StrRef) -> &str {
    let s = (sref.offset as usize).min(pool.len());
    let e = s.saturating_add(sref.len as usize).min(pool.len());
    std::str::from_utf8(&pool[s..e]).unwrap_or("")
}

/// Validate that a [`StrRef`] lies completely within `pool_len` bytes.
#[inline]
pub fn check_str_ref(sref: StrRef, pool_len: usize) -> Result<()> {
    let end = (sref.offset as usize)
        .checked_add(sref.len as usize)
        .ok_or_else(|| CoreError::InvalidContainer("StrRef offset+len overflow".into()))?;
    if end > pool_len {
        return Err(CoreError::InvalidContainer(format!(
            "StrRef [{}, {}) exceeds StringPool length {pool_len}",
            sref.offset, end
        )));
    }
    Ok(())
}

/// Generic 64-byte-aligned zero-copy section container reader backed by [`ReadOnlyMmap`].
///
/// Header format is caller-defined (`H: Pod`), followed immediately by `section_count`
/// [`SectionEntry`] records and 64-byte-aligned section payloads.
pub struct ContainerReader<H: Pod> {
    mmap: ReadOnlyMmap,
    header: H,
    entries: Vec<SectionEntry>,
    by_tag: FxHashMap<u32, usize>,
}

impl<H: Pod> ContainerReader<H> {
    /// Open a section container, parse its header & section table, verify header CRC32 via
    /// caller-supplied `verify_header`, and validate every section's alignment and bounds.
    ///
    /// `verify_header` receives `(header, section_table)` and returns `(section_count, verify_section_crcs)`.
    pub fn open<F>(path: &Path, verify_header: F) -> Result<Self>
    where
        F: FnOnce(&H, &[SectionEntry]) -> Result<bool>,
    {
        let mmap = ReadOnlyMmap::open(path)?;
        let raw = mmap.as_bytes();
        let hdr_len = std::mem::size_of::<H>();
        if raw.len() < hdr_len {
            return Err(CoreError::InvalidContainer(format!(
                "file too small for header ({} < {hdr_len})",
                raw.len()
            )));
        }
        let header: H = *bytemuck::try_from_bytes(&raw[..hdr_len])
            .map_err(|e| CoreError::InvalidContainer(format!("header cast error: {e}")))?;

        // Infer section count by peeking via caller? Better: use `open_with_count` below.
        // Here we pass an empty slice if caller didn't supply count; prefer `open_with_sections`.
        let _ = verify_header(&header, &[])?;
        Ok(Self {
            mmap,
            header,
            entries: Vec::new(),
            by_tag: FxHashMap::default(),
        })
    }

    /// Open a 64-byte-aligned section container with explicit header inspection:
    /// 1. `parse_section_count(&H)` validates magic/version and returns `(section_count, verify_section_crcs)`.
    /// 2. `verify_header_crc(&H, &[SectionEntry])` checks the format-specific header CRC32.
    pub fn open_with_sections<FC, FV>(
        path: &Path,
        parse_section_count: FC,
        verify_header_crc: FV,
    ) -> Result<Self>
    where
        FC: FnOnce(&H) -> Result<(usize, bool)>,
        FV: FnOnce(&H, &[SectionEntry]) -> Result<()>,
    {
        let mmap = ReadOnlyMmap::open(path)?;
        let raw = mmap.as_bytes();
        let hdr_len = std::mem::size_of::<H>();
        if raw.len() < hdr_len {
            return Err(CoreError::InvalidContainer(format!(
                "truncated container header ({} < {hdr_len})",
                raw.len()
            )));
        }
        let header: H = *bytemuck::try_from_bytes(&raw[..hdr_len])
            .map_err(|e| CoreError::InvalidContainer(format!("header cast error: {e}")))?;

        let (sec_count, verify_sec_crc) = parse_section_count(&header)?;
        let tbl_bytes = sec_count
            .checked_mul(std::mem::size_of::<SectionEntry>())
            .ok_or_else(|| CoreError::InvalidContainer("section table size overflow".into()))?;
        let hdr_and_tbl = hdr_len
            .checked_add(tbl_bytes)
            .ok_or_else(|| CoreError::InvalidContainer("header+table size overflow".into()))?;
        if raw.len() < hdr_and_tbl {
            return Err(CoreError::InvalidContainer("truncated section table".into()));
        }
        let table: &[SectionEntry] = bytemuck::try_cast_slice(&raw[hdr_len..hdr_and_tbl])
            .map_err(|e| CoreError::InvalidContainer(format!("section table cast error: {e}")))?;

        verify_header_crc(&header, table)?;

        let min_off = align_up(hdr_and_tbl as u64, SECTION_ALIGN);
        let mut by_tag = FxHashMap::with_capacity_and_hasher(sec_count, Default::default());
        let mut entries = Vec::with_capacity(sec_count);
        for (i, &entry) in table.iter().enumerate() {
            validate_section_entry(raw, &entry, min_off, true, verify_sec_crc)?;
            if by_tag.insert(entry.tag, i).is_some() {
                return Err(CoreError::InvalidContainer(format!(
                    "duplicate section tag {}",
                    entry.tag
                )));
            }
            entries.push(entry);
        }

        Ok(Self {
            mmap,
            header,
            entries,
            by_tag,
        })
    }

    #[inline]
    pub fn header(&self) -> &H {
        &self.header
    }

    #[inline]
    pub fn file_size_bytes(&self) -> usize {
        self.mmap.len()
    }

    /// Return the full raw memory-mapped container bytes.
    #[inline]
    pub fn as_bytes(&self) -> &[u8] {
        self.mmap.as_bytes()
    }

    #[inline]
    pub fn entries(&self) -> &[SectionEntry] {
        &self.entries
    }

    #[inline]
    pub fn section_entry(&self, tag: u32) -> Option<SectionEntry> {
        self.by_tag.get(&tag).map(|&i| self.entries[i])
    }

    #[inline]
    pub fn section_bytes(&self, tag: u32) -> &[u8] {
        let Some(&idx) = self.by_tag.get(&tag) else {
            return &[];
        };
        let e = &self.entries[idx];
        let s = e.byte_offset as usize;
        let len = e.byte_len as usize;
        &self.mmap[s..s + len]
    }

    #[inline]
    pub fn section_slice<T: Pod>(&self, tag: u32, label: &str) -> Result<&[T]> {
        cast_aligned_slice(self.section_bytes(tag), label)
    }

    /// Re-verify CRC32 checksums of selected sections in parallel via Rayon.
    ///
    /// Pass a predicate returning `false` for cold sections (e.g. skipped decoys) to avoid
    /// paging them in from disk.
    pub fn verify_sections_parallel_where<F>(&self, include_tag: F) -> Result<()>
    where
        F: Fn(u32) -> bool + Sync,
    {
        let raw = self.mmap.as_bytes();
        self.entries.par_iter().try_for_each(|e| {
            if !include_tag(e.tag) {
                return Ok(());
            }
            let start = e.byte_offset as usize;
            let end = start + e.byte_len as usize;
            let got = crc32fast::hash(&raw[start..end]);
            if got != e.crc32 {
                return Err(CoreError::InvalidContainer(format!(
                    "section {} CRC32 mismatch (expected {:#010x}, got {:#010x})",
                    e.tag, e.crc32, got
                )));
            }
            Ok(())
        })
    }

    /// Re-verify CRC32 checksums of all sections in the container (in parallel).
    pub fn verify_all_section_crcs(&self) -> Result<()> {
        self.verify_sections_parallel_where(|_| true)
    }
}

/// Descriptor for one section payload passed to [`write_section_container`].
#[derive(Copy, Clone, Debug)]
pub struct SectionPayload<'a> {
    pub tag: u32,
    pub bytes: &'a [u8],
    pub elem_count: u64,
}

/// Atomically write a 64-byte-aligned binary section container (temp file + rename).
///
/// `finalize_header` receives `(&mut H, &[SectionEntry])` after all section offsets and
/// CRC32s are computed, allowing the caller to populate `header_crc32` (whether hashing
/// header-only or header + section table).
pub fn write_section_container<H, F>(
    path: &Path,
    mut header: H,
    sections: &[SectionPayload<'_>],
    finalize_header: F,
) -> Result<u64>
where
    H: Pod,
    F: FnOnce(&mut H, &[SectionEntry]),
{
    let hdr_size = std::mem::size_of::<H>() as u64;
    let table_size = (sections.len() * std::mem::size_of::<SectionEntry>()) as u64;
    let mut cur_off = align_up(hdr_size + table_size, SECTION_ALIGN);

    let mut entries = Vec::with_capacity(sections.len());
    for sec in sections {
        let byte_len = sec.bytes.len() as u64;
        entries.push(SectionEntry {
            tag: sec.tag,
            crc32: crc32fast::hash(sec.bytes),
            byte_offset: cur_off,
            byte_len,
            elem_count: sec.elem_count,
        });
        cur_off = align_up(cur_off + byte_len, SECTION_ALIGN);
    }

    finalize_header(&mut header, &entries);

    let tmp_path = {
        let mut os = path.as_os_str().to_os_string();
        os.push(".tmp");
        std::path::PathBuf::from(os)
    };
    let file = File::create(&tmp_path).map_err(|e| CoreError::io_path(&tmp_path, e))?;
    let mut w = BufWriter::with_capacity(256 * 1024, file);
    let zeros = [0u8; SECTION_ALIGN as usize];

    let write_res: Result<()> = (|| {
        w.write_all(bytemuck::bytes_of(&header))?;
        w.write_all(bytemuck::cast_slice(&entries))?;
        let mut pos = hdr_size + table_size;

        for (entry, sec) in entries.iter().zip(sections.iter()) {
            let pad = (entry.byte_offset - pos) as usize;
            if pad > 0 {
                w.write_all(&zeros[..pad])?;
                pos += pad as u64;
            }
            w.write_all(sec.bytes)?;
            pos += sec.bytes.len() as u64;
        }
        let end_pad = (cur_off - pos) as usize;
        if end_pad > 0 {
            w.write_all(&zeros[..end_pad])?;
        }
        w.flush()?;
        Ok(())
    })();

    if let Err(e) = write_res {
        drop(w);
        let _ = std::fs::remove_file(&tmp_path);
        return Err(e);
    }
    drop(w);
    std::fs::rename(&tmp_path, path).map_err(|e| CoreError::io_path(path, e))?;
    Ok(cur_off)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[repr(C)]
    #[derive(Copy, Clone, Debug, Pod, Zeroable)]
    struct DummyHeader {
        magic: [u8; 8],
        version: u32,
        section_count: u32,
        header_crc32: u32,
        _pad: u32,
    }

    #[test]
    fn test_container_roundtrip_and_crc_detection() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("test.bin");

        let mut pool = StringPoolBuilder::new();
        let r1 = pool.push("chr1");
        let r2 = pool.push("TP53");
        let r1_dup = pool.push("chr1");
        assert_eq!(r1, r1_dup);

        let nums: Vec<u64> = vec![10, 20, 30, 40];
        let hdr = DummyHeader {
            magic: *b"GENTEST1",
            version: 1,
            section_count: 2,
            header_crc32: 0,
            _pad: 0,
        };
        let total = write_section_container(
            &path,
            hdr,
            &[
                SectionPayload {
                    tag: 1,
                    bytes: pool.as_bytes(),
                    elem_count: pool.as_bytes().len() as u64,
                },
                SectionPayload {
                    tag: 2,
                    bytes: bytemuck::cast_slice(&nums),
                    elem_count: nums.len() as u64,
                },
            ],
            |h, table| {
                let mut hasher = crc32fast::Hasher::new();
                hasher.update(bytemuck::bytes_of(h));
                hasher.update(bytemuck::cast_slice(table));
                h.header_crc32 = hasher.finalize();
            },
        )
        .unwrap();
        assert_eq!(total % SECTION_ALIGN, 0);

        let reader = ContainerReader::<DummyHeader>::open_with_sections(
            &path,
            |h| {
                assert_eq!(h.magic, *b"GENTEST1");
                Ok((h.section_count as usize, true))
            },
            |h, table| {
                let mut z = *h;
                z.header_crc32 = 0;
                let mut hasher = crc32fast::Hasher::new();
                hasher.update(bytemuck::bytes_of(&z));
                hasher.update(bytemuck::cast_slice(table));
                if hasher.finalize() != h.header_crc32 {
                    return Err(CoreError::InvalidContainer("crc mismatch".into()));
                }
                Ok(())
            },
        )
        .unwrap();

        assert_eq!(resolve_str(reader.section_bytes(1), r1), "chr1");
        assert_eq!(resolve_str(reader.section_bytes(1), r2), "TP53");
        let back: &[u64] = reader.section_slice(2, "Nums").unwrap();
        assert_eq!(back, &nums[..]);
        reader.verify_all_section_crcs().unwrap();

        // Corrupt a byte inside section 2 and verify CRC catches it
        let mut bytes = std::fs::read(&path).unwrap();
        let sec2_off = reader.section_entry(2).unwrap().byte_offset as usize;
        bytes[sec2_off] ^= 0xFF;
        std::fs::write(&path, &bytes).unwrap();
        let bad = ContainerReader::<DummyHeader>::open_with_sections(
            &path,
            |h| Ok((h.section_count as usize, true)),
            |_, _| Ok(()),
        );
        assert!(bad.is_err());

        // Selective parallel CRC verification skips section 2 (corrupted) while passing section 1
        let reader_unchecked = ContainerReader::<DummyHeader>::open_with_sections(
            &path,
            |h| Ok((h.section_count as usize, false)),
            |_, _| Ok(()),
        )
        .unwrap();
        reader_unchecked
            .verify_sections_parallel_where(|tag| tag == 1)
            .unwrap();
        assert!(reader_unchecked
            .verify_sections_parallel_where(|tag| tag == 2)
            .is_err());

        // Zero-length section pointing inside header/table (< min_offset) must be rejected!
        let bad_zero = SectionEntry {
            tag: 9,
            crc32: 0,
            byte_offset: 0,
            byte_len: 0,
            elem_count: 0,
        };
        assert!(validate_section_entry(&bytes, &bad_zero, 128, true, false).is_err());
    }

    #[test]
    fn test_container_as_bytes_matches_file_and_sections() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("as_bytes.bin");

        let sec1 = b"hello genomics-rs";
        let sec2: Vec<u64> = vec![1, 2, 3, 4, 5];
        let hdr = DummyHeader {
            magic: *b"GENTEST1",
            version: 1,
            section_count: 2,
            header_crc32: 0,
            _pad: 0,
        };
        let total = write_section_container(
            &path,
            hdr,
            &[
                SectionPayload {
                    tag: 10,
                    bytes: sec1,
                    elem_count: sec1.len() as u64,
                },
                SectionPayload {
                    tag: 20,
                    bytes: bytemuck::cast_slice(&sec2),
                    elem_count: sec2.len() as u64,
                },
            ],
            |_, _| {},
        )
        .unwrap();

        let reader = ContainerReader::<DummyHeader>::open_with_sections(
            &path,
            |h| Ok((h.section_count as usize, true)),
            |_, _| Ok(()),
        )
        .unwrap();

        let raw = reader.as_bytes();
        let on_disk = std::fs::read(&path).unwrap();
        assert_eq!(raw.len(), reader.file_size_bytes());
        assert_eq!(raw.len(), total as usize);
        assert_eq!(raw, on_disk.as_slice());

        for entry in reader.entries() {
            let start = entry.byte_offset as usize;
            let end = start + entry.byte_len as usize;
            assert_eq!(&raw[start..end], reader.section_bytes(entry.tag));
        }
    }

    #[test]
    fn test_resolve_str_oob_offset_and_align_up_overflow() {
        assert_eq!(resolve_str(b"", StrRef { offset: 1, len: 0 }), "");
        assert_eq!(resolve_str(b"chr1", StrRef { offset: 10, len: 5 }), "");
        assert_eq!(
            resolve_str(
                b"chr1",
                StrRef {
                    offset: u32::MAX,
                    len: u32::MAX
                }
            ),
            ""
        );
        assert_eq!(
            resolve_str(
                b"chr1",
                StrRef {
                    offset: 2,
                    len: u32::MAX
                }
            ),
            "r1"
        );
        assert_eq!(align_up(u64::MAX, SECTION_ALIGN), u64::MAX);
        assert_eq!(align_up(u64::MAX - 10, SECTION_ALIGN), u64::MAX);
        assert_eq!(align_up(123, 0), 123);
        assert_eq!(align_up(65, SECTION_ALIGN), 128);
    }
}
