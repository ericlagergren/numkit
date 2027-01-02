//! Pin the sequence of inputs independently from the computed answers.

/// FNV-1a over the first field and a newline, independent of file line endings.
pub fn rows(data: &str, count: usize, fingerprint: u64) -> std::str::Lines<'_> {
    assert_eq!(data.lines().count(), count, "fixture row count");
    let mut hash = 0xcbf29ce484222325u64;
    for line in data.lines() {
        let key = line.split_once(' ').map_or(line, |(key, _)| key);
        assert!(
            !key.is_empty() && key.len() < line.len(),
            "invalid fixture row"
        );
        for b in key.bytes().chain(std::iter::once(b'\n')) {
            hash = (hash ^ u64::from(b)).wrapping_mul(0x100000001b3);
        }
    }
    assert_eq!(hash, fingerprint, "fixture input identities");
    data.lines()
}
