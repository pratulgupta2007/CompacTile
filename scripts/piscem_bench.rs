// Exact k=31 Count, Absent, Loc-U, Loc-S, and 64-bit hit-digest comparator for piscem-rs 0.12.1
// Build against piscem-rs = "0.12.1" (matching piscem 0.25.0 / sshash-lib 0.8.1).
use piscem_rs::index::reference_index::ReferenceIndex;
use std::{collections::HashMap, env, fs, hint::black_box, path::Path, time::Instant};

fn digest(mut x: u64, [id, p, s]: [u32; 3]) -> u64 {
    let mut k = (u64::from(id) << 33) | (u64::from(p) << 1) | u64::from(s);
    k = (k ^ (k >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    k = (k ^ (k >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^= k ^ (k >> 31);
    x.wrapping_mul(1099511628211)
}

fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 5, "piscem_bench PREFIX NAMES.tsv QUERIES.txt verify|count|loc|locs");
    let mode = a[4].as_str();
    assert!(matches!(mode, "verify" | "count" | "loc" | "locs"));
    let ri = ReferenceIndex::load(Path::new(&a[1]), false, false).unwrap();
    assert_eq!((ri.k(), ri.m()), (31, 19));

    let mut names = HashMap::new();
    for (j, row) in fs::read_to_string(&a[2]).unwrap().lines().enumerate() {
        let (name, len) = row.split_once('\t').unwrap();
        assert!(
            j < (1usize << 31) && names.insert(name.to_owned(), (j as u32, len.parse::<u64>().unwrap())).is_none(),
            "duplicate name"
        );
    }
    let mut remap = Vec::new();
    for j in 0..ri.num_refs() {
        let name = ri.ref_name(j).split_whitespace().next().unwrap();
        let (id, len) = names.remove(name).expect("unmatched piscem name");
        assert_eq!(ri.ref_len(j), len, "reference length differs for {name}");
        remap.push(id);
    }
    assert!(names.is_empty(), "missing FASTA record");

    let raw = fs::read_to_string(&a[3]).unwrap();
    let qs: Vec<_> = raw.lines().filter(|s| !s.is_empty()).map(|s| s.as_bytes()).collect();
    assert!(!qs.is_empty() && qs.iter().all(|q| q.len() == 31 && q.iter().all(|c| b"ACGT".contains(c))));

    let mut engine = ri.dict().create_streaming_query::<31>();
    let enc = ri.encoding();
    let check = mode == "verify";
    let mut out: Vec<[u32; 3]> = Vec::new();
    let mut times = Vec::new();
    let mut hits = None;
    let n_reps = if check { 1 } else { 4 };

    for rep in 0..n_reps {
        let mut total = 0u64;
        let mut hash = 14695981039346656037u64;
        let start = Instant::now();
        for q in &qs {
            engine.reset();
            let r = engine.lookup(q);
            let Some(proj) = ri.resolve_lookup(&r) else { continue };
            total += proj.num_hits() as u64;
            if mode == "count" { continue; }
            out.clear();
            for entry in proj.ref_range().iter() {
                let h = proj.decode_hit(entry, &enc);
                let rid = remap[enc.transcript_id(entry) as usize];
                out.push([rid, h.pos, (!h.is_fw) as u32]);
            }
            if mode == "locs" || check {
                if out.len() > 1 {
                    out.sort_unstable();
                }
            }
            black_box(out.as_slice());
            if check {
                assert_eq!(out.len(), proj.num_hits());
                for &hit in &out {
                    hash = digest(hash, hit);
                }
            }
        }
        if rep > 0 { times.push(start.elapsed().as_nanos()); }
        if let Some(prev) = hits.replace(total) { assert_eq!(prev, total); }
        if check {
            println!("mode=verify queries={} hits={total} hit_digest={hash:016x}", qs.len());
        }
    }
    if !check {
        times.sort_unstable();
        let med = times[1];
        let tot = hits.unwrap();
        let ns_q = (med as f64) / (qs.len() as f64);
        let ns_occ = if tot > 0 { (med as f64) / (tot as f64) } else { 0.0 };
        println!("mode={mode} queries={} hits={tot} median_ns={med} ns_per_q={ns_q:.2} ns_per_occ={ns_occ:.3} samples_ns={times:?}", qs.len());
    }
}
