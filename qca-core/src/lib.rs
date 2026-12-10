use semver::{BuildMetadata, Prerelease, Version};

pub mod design;
pub mod objects;
pub mod simulation;

pub mod analysis;

/// Parses a decimal number at compile time.
const fn parse_version_number(s: &str) -> u64 {
    let bytes = s.as_bytes();
    let mut value = 0;
    let mut i = 0;
    while i < bytes.len() {
        value = value * 10 + (bytes[i] - b'0') as u64;
        i += 1;
    }
    value
}

/// Version of QCACore (the qca-core crate), stored in every design and
/// simulation file.
pub const QCA_CORE_VERSION: Version = Version {
    major: parse_version_number(env!("CARGO_PKG_VERSION_MAJOR")),
    minor: parse_version_number(env!("CARGO_PKG_VERSION_MINOR")),
    patch: parse_version_number(env!("CARGO_PKG_VERSION_PATCH")),
    pre: Prerelease::EMPTY,
    build: BuildMetadata::EMPTY,
};
pub fn get_qca_core_version() -> String {
    QCA_CORE_VERSION.to_string()
}
