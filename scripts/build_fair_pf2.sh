#!/usr/bin/env bash
set -euo pipefail
REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
PF2_SRC_DIR="${PF2_SRC_DIR:-$HOME/pufferfish2}"
export PF2_BUILD_DIR="${PF2_BUILD_DIR:-$REPO_DIR/build/pf2_fair_build}"
BDIR="$PF2_BUILD_DIR"
OUT_LIB="${1:-${PF2_OUT_DIR:-$REPO_DIR/build}/libpufferfish_fair_u64.a}"
mkdir -p "$BDIR" "$(dirname "$OUT_LIB")"
if [ ! -f "$BDIR/Cargo.toml" ]; then
    cp -r "$PF2_SRC_DIR"/{Cargo.toml,src,benches} "$BDIR/"
    [ -f "$PF2_SRC_DIR/Cargo.lock" ] && cp "$PF2_SRC_DIR/Cargo.lock" "$BDIR/"
    sed -i 's/bincode = ">=1.3.3"/bincode = "=1.3.3"/' "$BDIR/Cargo.toml"
fi
cp "$REPO_DIR/src/dense.rs" "$BDIR/src/"

# 1. Patch upstream Pufferfish2 off-by-one bug in nonsamp_hits_as_contig_occs_w_cache
python3 - << 'PY'
from pathlib import Path
import os
p = Path(os.environ.get("PF2_BUILD_DIR", Path.cwd() / "build/pf2_fair_build")) / "src/index/sparse_contig_index/wm_sparse_projected_hits.rs"
s = p.read_text()
old = """        for occ_rank in 0..self.len() {
            let contig_info = walker.walk_with_cache(cache);
            walker.reset(self, occ_rank);
            occs.push(contig_info)
        }"""
new = """        for occ_rank in 0..self.len() {
            if occ_rank > 0 {
                walker.reset(self, occ_rank);
            }
            let contig_info = walker.walk_with_cache(cache);
            occs.push(contig_info)
        }"""
if old in s:
    p.write_text(s.replace(old, new, 1))
    print("Patched upstream WMWalkCache off-by-one bug.")
else:
    assert new in s, "Expected upstream loop not found"
    print("Upstream WMWalkCache patch already applied.")
PY

# 2. Write fair zero-overhead buffer FFI (dense_buffer, dense_unitig_query, dense_project_contig, wm_cached_open/close/buffer)
cat << 'EOF' > "$BDIR/src/buffer.rs"
use crate::index::{prelude::*, MappedOrientation};
use crate::index::projected_hits::ProjectedHits;
use crate::index::sparse_contig_index::WMWalkCache;
use kmers::naive_impl::{CanonicalKmer, Kmer};
use std::{ffi::{c_char, c_void, CStr}, slice};

#[no_mangle]
pub unsafe extern "C" fn dense_count(
    pi: *const DenseIndex, word: *const u8,
) -> usize {
    let k = CanonicalKmer::from(slice::from_raw_parts(word, 15));
    match (&*pi).get_ref_pos(&k) {
        Some(h) => h.len(),
        None => 0,
    }
}

#[no_mangle]
pub unsafe extern "C" fn dense_buffer(
    pi: *const DenseIndex, word: *const u8, ctx: *mut c_void,
    allocate: extern "C" fn(*mut c_void, usize) -> *mut [u32; 3],
) {
    let k = CanonicalKmer::from(slice::from_raw_parts(word, 15));
    if let Some(h) = (&*pi).get_ref_pos(&k) {
        let n = h.len();
        if n == 0 { return; }
        let out = slice::from_raw_parts_mut(allocate(ctx, n), n);
        for (i, v) in out.iter_mut().enumerate() {
            let x = h.decode_hit(i);
            *v = [x.ref_id as u32, x.pos as u32, (x.orientation == MappedOrientation::Backward) as u32];
        }
    }
}

#[no_mangle]
pub unsafe extern "C" fn dense_unitig_query(
    pi: *const DenseIndex, word: *const u8,
    out_ctg: *mut u32, out_off: *mut u32, out_fw: *mut u8,
) -> u8 {
    let k = CanonicalKmer::from(slice::from_raw_parts(word, 15));
    if let Some(h) = (&*pi).get_ref_pos(&k) {
        *out_ctg = h.contig_id as u32;
        *out_off = h.offset as u32;
        *out_fw = (h.mapped_orientation == MappedOrientation::Forward) as u8;
        return 1;
    }
    0
}

#[no_mangle]
pub unsafe extern "C" fn dense_project_contig(
    pi: *const DenseIndex, ctg: u32, off: u32, fw: u8,
    ctx: *mut c_void, allocate: extern "C" fn(*mut c_void, usize) -> *mut [u32; 3],
) {
    let index = &*pi;
    let contig_id = ctg as usize;
    let contig_len = index.contig_len(contig_id);
    let hits = index.get_encoded_contig_occs(contig_id);
    let h = ProjectedHits {
        kmer: Kmer::from_u64(0, 15),
        mapped_orientation: if fw != 0 { MappedOrientation::Forward } else { MappedOrientation::Backward },
        offset: off as usize,
        hits,
        contig_len,
        contig_id,
    };
    let n = h.len();
    if n == 0 { return; }
    let out = slice::from_raw_parts_mut(allocate(ctx, n), n);
    for (i, v) in out.iter_mut().enumerate() {
        let x = h.decode_hit(i);
        *v = [x.ref_id as u32, x.pos as u32, (x.orientation == MappedOrientation::Backward) as u32];
    }
}

#[repr(C)]
#[derive(Copy, Clone)]
pub struct WeightedVote {
    pub key: u64,
    pub count: u32,
    pub _pad: u32,
}

#[no_mangle]
pub unsafe extern "C" fn dense_project_votes(
    pi: *const DenseIndex, ctg: u32, off: u32, fw: u8,
    read_pos: i32, weight: u32,
    ctx: *mut c_void, reserve_append: extern "C" fn(*mut c_void, usize) -> *mut WeightedVote,
) -> usize {
    let index = &*pi;
    let contig_id = ctg as usize;
    let contig_len = index.contig_len(contig_id);
    let hits = index.get_encoded_contig_occs(contig_id);
    let h = ProjectedHits {
        kmer: Kmer::from_u64(0, 15),
        mapped_orientation: if fw != 0 { MappedOrientation::Forward } else { MappedOrientation::Backward },
        offset: off as usize,
        hits,
        contig_len,
        contig_id,
    };
    let n = h.len();
    if n == 0 { return 0; }
    let out = slice::from_raw_parts_mut(reserve_append(ctx, n), n);
    for (i, v) in out.iter_mut().enumerate() {
        let x = h.decode_hit(i);
        let strand = (x.orientation == MappedOrientation::Backward) as u64;
        let d: i32 = if strand == 0 { (x.pos as i32) - read_pos } else { (x.pos as i32) + read_pos };
        let key = ((x.ref_id as u64) << 33) | (((d.wrapping_add(0x40000000) as u32) as u64) << 1) | strand;
        *v = WeightedVote { key, count: weight, _pad: 0 };
    }
    n
}

#[no_mangle]
pub unsafe extern "C" fn dense_project_votes_stream(
    pi: *const DenseIndex, ctg: u32, off: u32, fw: u8,
    read_pos: i32, weight: u32,
    ctx: *mut c_void, flush_chunk: extern "C" fn(*mut c_void, *const WeightedVote, usize),
) -> usize {
    let index = &*pi;
    let contig_id = ctg as usize;
    let contig_len = index.contig_len(contig_id);
    let hits = index.get_encoded_contig_occs(contig_id);
    let h = ProjectedHits {
        kmer: Kmer::from_u64(0, 15),
        mapped_orientation: if fw != 0 { MappedOrientation::Forward } else { MappedOrientation::Backward },
        offset: off as usize,
        hits,
        contig_len,
        contig_id,
    };
    let n = h.len();
    let mut buf: [std::mem::MaybeUninit<WeightedVote>; 512] = std::mem::MaybeUninit::uninit().assume_init();
    let mut m = 0usize;
    for i in 0..n {
        let x = h.decode_hit(i);
        let strand = (x.orientation == MappedOrientation::Backward) as u64;
        let d: i32 = if strand == 0 { (x.pos as i32) - read_pos } else { (x.pos as i32) + read_pos };
        let key = ((x.ref_id as u64) << 33) | (((d.wrapping_add(0x40000000) as u32) as u64) << 1) | strand;
        buf[m].write(WeightedVote { key, count: weight, _pad: 0 });
        m += 1;
        if m == 512 {
            flush_chunk(ctx, buf.as_ptr() as *const WeightedVote, 512);
            m = 0;
        }
    }
    if m > 0 {
        flush_chunk(ctx, buf.as_ptr() as *const WeightedVote, m);
    }
    n
}

#[no_mangle]
pub unsafe extern "C" fn dense_count_k(
    pi: *const DenseIndex, word: *const u8, klen: usize,
) -> usize {
    let k = CanonicalKmer::from(slice::from_raw_parts(word, klen));
    match (&*pi).get_ref_pos(&k) {
        Some(h) => h.len(),
        None => 0,
    }
}

#[no_mangle]
pub unsafe extern "C" fn dense_buffer_k(
    pi: *const DenseIndex, word: *const u8, klen: usize, ctx: *mut c_void,
    allocate: extern "C" fn(*mut c_void, usize) -> *mut [u32; 3],
) {
    let k = CanonicalKmer::from(slice::from_raw_parts(word, klen));
    if let Some(h) = (&*pi).get_ref_pos(&k) {
        let n = h.len();
        if n == 0 { return; }
        let out = slice::from_raw_parts_mut(allocate(ctx, n), n);
        for (i, v) in out.iter_mut().enumerate() {
            let x = h.decode_hit(i);
            *v = [x.ref_id as u32, x.pos as u32, (x.orientation == MappedOrientation::Backward) as u32];
        }
    }
}

#[no_mangle]
pub unsafe extern "C" fn dense_unitig_query_k(
    pi: *const DenseIndex, word: *const u8, klen: usize,
    out_ctg: *mut u32, out_off: *mut u32, out_fw: *mut u8,
) -> u8 {
    let k = CanonicalKmer::from(slice::from_raw_parts(word, klen));
    if let Some(h) = (&*pi).get_ref_pos(&k) {
        *out_ctg = h.contig_id as u32;
        *out_off = h.offset as u32;
        *out_fw = (h.mapped_orientation == MappedOrientation::Forward) as u8;
        return 1;
    }
    0
}

#[no_mangle]
pub unsafe extern "C" fn dense_count_u64_k(
    pi: *const DenseIndex, fw_u64: u64, klen: usize,
) -> usize {
    let k = CanonicalKmer::from_u64(fw_u64, klen as u8);
    match (&*pi).get_ref_pos(&k) {
        Some(h) => h.len(),
        None => 0,
    }
}

#[no_mangle]
pub unsafe extern "C" fn dense_buffer_u64_k(
    pi: *const DenseIndex, fw_u64: u64, klen: usize, ctx: *mut c_void,
    allocate: extern "C" fn(*mut c_void, usize) -> *mut [u32; 3],
) {
    let k = CanonicalKmer::from_u64(fw_u64, klen as u8);
    if let Some(h) = (&*pi).get_ref_pos(&k) {
        let n = h.len();
        if n == 0 { return; }
        let out = slice::from_raw_parts_mut(allocate(ctx, n), n);
        for (i, v) in out.iter_mut().enumerate() {
            let x = h.decode_hit(i);
            *v = [x.ref_id as u32, x.pos as u32, (x.orientation == MappedOrientation::Backward) as u32];
        }
    }
}

#[no_mangle]
pub unsafe extern "C" fn dense_unitig_query_u64_k(
    pi: *const DenseIndex, fw_u64: u64, klen: usize,
    out_ctg: *mut u32, out_off: *mut u32, out_fw: *mut u8, out_occ: *mut u32,
) -> u8 {
    let k = CanonicalKmer::from_u64(fw_u64, klen as u8);
    if let Some(h) = (&*pi).get_ref_pos(&k) {
        *out_ctg = h.contig_id as u32;
        *out_off = h.offset as u32;
        *out_fw = (h.mapped_orientation == MappedOrientation::Forward) as u8;
        if !out_occ.is_null() { *out_occ = h.len() as u32; }
        return 1;
    }
    0
}

#[no_mangle]
pub unsafe extern "C" fn dense_project_votes_k(
    pi: *const DenseIndex, ctg: u32, off: u32, fw: u8,
    read_pos: i32, weight: u32, klen: usize,
    ctx: *mut c_void, reserve_append: extern "C" fn(*mut c_void, usize) -> *mut WeightedVote,
) -> usize {
    let index = &*pi;
    let contig_id = ctg as usize;
    let contig_len = index.contig_len(contig_id);
    let hits = index.get_encoded_contig_occs(contig_id);
    let h = ProjectedHits {
        kmer: Kmer::from_u64(0, klen as u8),
        mapped_orientation: if fw != 0 { MappedOrientation::Forward } else { MappedOrientation::Backward },
        offset: off as usize,
        hits,
        contig_len,
        contig_id,
    };
    let n = h.len();
    if n == 0 { return 0; }
    let out = slice::from_raw_parts_mut(reserve_append(ctx, n), n);
    for (i, v) in out.iter_mut().enumerate() {
        let x = h.decode_hit(i);
        let strand = (x.orientation == MappedOrientation::Backward) as u64;
        let d: i32 = if strand == 0 { (x.pos as i32) - read_pos } else { (x.pos as i32) + read_pos };
        let key = ((x.ref_id as u64) << 33) | (((d.wrapping_add(0x40000000) as u32) as u64) << 1) | strand;
        *v = WeightedVote { key, count: weight, _pad: 0 };
    }
    n
}

#[no_mangle]
pub unsafe extern "C" fn dense_project_votes_stream_k(
    pi: *const DenseIndex, ctg: u32, off: u32, fw: u8,
    read_pos: i32, weight: u32, klen: usize,
    ctx: *mut c_void, flush_chunk: extern "C" fn(*mut c_void, *const WeightedVote, usize),
) -> usize {
    let index = &*pi;
    let contig_id = ctg as usize;
    let contig_len = index.contig_len(contig_id);
    let hits = index.get_encoded_contig_occs(contig_id);
    let h = ProjectedHits {
        kmer: Kmer::from_u64(0, klen as u8),
        mapped_orientation: if fw != 0 { MappedOrientation::Forward } else { MappedOrientation::Backward },
        offset: off as usize,
        hits,
        contig_len,
        contig_id,
    };
    let n = h.len();
    let mut buf: [std::mem::MaybeUninit<WeightedVote>; 512] = std::mem::MaybeUninit::uninit().assume_init();
    let mut m = 0usize;
    for i in 0..n {
        let x = h.decode_hit(i);
        let strand = (x.orientation == MappedOrientation::Backward) as u64;
        let d: i32 = if strand == 0 { (x.pos as i32) - read_pos } else { (x.pos as i32) + read_pos };
        let key = ((x.ref_id as u64) << 33) | (((d.wrapping_add(0x40000000) as u32) as u64) << 1) | strand;
        buf[m].write(WeightedVote { key, count: weight, _pad: 0 });
        m += 1;
        if m == 512 {
            flush_chunk(ctx, buf.as_ptr() as *const WeightedVote, 512);
            m = 0;
        }
    }
    if m > 0 {
        flush_chunk(ctx, buf.as_ptr() as *const WeightedVote, m);
    }
    n
}

pub struct WmHandle {
    index: *mut WMSparseDenseIndex,
    cache: WMWalkCache<'static, WMSparseDenseIndex>,
}

#[no_mangle]
pub unsafe extern "C" fn wm_cached_open(path: *const c_char) -> *mut WmHandle {
    let index = Box::into_raw(Box::new(
        WMSparseDenseIndex::deserialize_from(CStr::from_ptr(path).to_str().unwrap()).unwrap(),
    ));
    let cache = WMWalkCache::new(5000);
    Box::into_raw(Box::new(WmHandle { index, cache }))
}

#[no_mangle]
pub unsafe extern "C" fn wm_cached_close(h: *mut WmHandle) {
    let boxed = Box::from_raw(h);
    let idx_ptr = boxed.index;
    drop(boxed.cache);
    drop(Box::from_raw(idx_ptr));
}

#[no_mangle]
pub unsafe extern "C" fn wm_buffer(
    handle: *mut WmHandle, word: *const u8, ctx: *mut c_void,
    allocate: extern "C" fn(*mut c_void, usize) -> *mut [u32; 3],
) {
    let hnd = &mut *handle;
    let idx_ref: &'static WMSparseDenseIndex = &*hnd.index;
    let k = CanonicalKmer::from(std::str::from_utf8(slice::from_raw_parts(word, 15)).unwrap());
    if let Some(h) = idx_ref.get_ref_pos(&k) {
        let hits = h.as_vec_w_cache(&mut hnd.cache);
        let out = slice::from_raw_parts_mut(allocate(ctx, hits.len()), hits.len());
        for (i, x) in hits.into_iter().enumerate() {
            out[i] = [x.ref_id as u32, x.pos as u32, (x.orientation == MappedOrientation::Backward) as u32];
        }
    }
}
EOF
grep -q 'pub mod dense;' "$BDIR/src/lib.rs" || printf '\npub mod dense;\npub mod buffer;\n' >> "$BDIR/src/lib.rs"
grep -q 'crate-type' "$BDIR/Cargo.toml" || sed -i '/^\[lib\]/a crate-type = ["staticlib"]' "$BDIR/Cargo.toml"

cd "$BDIR"
# Match -march=native on the host CPU (override via PF2_RUSTFLAGS if cross-building)
export RUSTFLAGS="${PF2_RUSTFLAGS:--C target-cpu=native}"
CARGO_BIN="$(command -v cargo || echo "$HOME/.cargo/bin/cargo")"
"$CARGO_BIN" build --lib --release ${CARGO_EXTRA_ARGS:-} -j4

LIB="$BDIR/target/release/libpufferfish.a"
echo "POPCNT count:" $(objdump -d "$LIB" | grep -c '\bpopcnt')
echo "PDEP count:  " $(objdump -d "$LIB" | grep -c '\bpdep')
cp "$LIB" "$OUT_LIB"
ls -lh "$OUT_LIB"
