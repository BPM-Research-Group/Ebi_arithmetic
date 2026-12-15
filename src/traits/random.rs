use malachite::base::random::Seed;
use rand::RngCore;

pub trait Random {
    /// Returns a random number between 0 (exclusive) and 1 (inclusive).
    /// The `bit-length` is a measure for the complexity of the returned number in exact mode (has no effect in approximate mode).
    fn random_non_zero_probability(bit_length: u64, seed: Seed) -> Self;

    fn random_seed() -> Seed {
        let mut rng = rand::rng();
        let mut buf = [0u8; 32];
        rng.fill_bytes(&mut buf);
        Seed::from_bytes(buf)
    }
}
