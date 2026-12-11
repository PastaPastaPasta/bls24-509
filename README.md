# bls24-verify

Verification of BLS signatures on the pairing curve BLS24-509, in pure Rust, as
Dash's post-quantum plan uses it for masternode and quorum signatures.

> **Experimental, verification only, not audited.** Nothing here runs in
> constant time: every input is public data. There is no secret key type and no
> signing function. Do not use it for anything that holds value until it has had
> an independent security review.

## Scope

- Points: signatures in G1 (64 bytes), public keys in G2 (256 bytes). Decoding
  checks the flags, that every coordinate is below the field prime, that the
  point is on the curve and that it is in the group of prime order, and names
  the check that failed.
- `hash_to_curve` of RFC 9380 to G1 (`expand_message_xmd` over SHA-384, the
  Shallue-van de Woestijne map), the optimal ate pairing.
- Verification of a signature, of an aggregate over distinct messages, of
  signatures of one message under the sum of their keys, and of a proof of
  possession over a 32-byte `m_pop`.
- Recovery of a signature from threshold shares, and a member's public key
  share from a verification vector.

`no_std` with `alloc`. No `unsafe`. Dependencies: `bitcoin_hashes` (SHA-384)
and `thiserror`. Builds for `wasm32-unknown-unknown`, `wasm32-wasip1`, Android,
iOS and bare-metal targets; there is no target-specific code.

## Conformance

`tests/data/vectors` is the frozen cross-implementation vector suite
`bls24-509`, format 2, unchanged. The tests write every file of the suite and
its `MANIFEST.json` again from the inputs alone, compare the bytes, and require
the manifest's SHA-256 to be
`5274d1ef4b1b8fd74890e957624da2c1819323dd2cb27d6406d4a7b553aa02c7`. Format 2
differs from format 1 (manifest `e7d54e51…`) in the generator of G2, which is
`[h2](2, y)` with the larger `y`, and in KeyGen, which is over SHA-512; format 1
keys and the vectors that follow from them do not verify here. The suite and
`tests/data/differential.json` are written by a reference implementation in
plain Python integers that shares no code with this crate, and the C++
BLS24-509 library built on RELIC reproduces the same suite. See
[`tests/data/README.md`](tests/data/README.md).

## Provenance

The code was written for `dashpay/rust-dashcore` (branch
`feat/bls24-509-verify`, commit `770a62e06a38aeff004af496020b57b0c33dedbb`) and
moved here with its history; the first two commits are those, limited to the
BLS24-509 paths.

## Tests

```sh
cargo test --release
cargo test --release --target wasm32-wasip1   # with wasmtime as the runner
cargo +nightly fuzz run decode fuzz/seeds/decode
```

The minimum supported Rust version is 1.89.

## License

MIT, see [LICENSE](LICENSE).
