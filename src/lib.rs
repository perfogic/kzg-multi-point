mod consts;
mod kzg;
mod test_formats;
mod trusted_setup;
mod utils;

pub use consts::{
    BYTES_PER_BLOB, BYTES_PER_COMMITMENT, BYTES_PER_FIELD_ELEMENT, BYTES_PER_G1, BYTES_PER_G2,
    BYTES_PER_PROOF, FIELD_ELEMENTS_PER_BLOB,
};
pub use kzg::{Blob, Bytes32, Bytes48, Error, Kzg, KzgCommitment, KzgProof, KzgSettings};
pub use trusted_setup::TrustedSetup;

#[cfg(test)]
mod tests {
    use super::kzg::*;
    use super::*;
    use std::fs;
    use std::path::PathBuf;
    use test_formats::*;

    const TRUSTED_SETUP: &str = "trusted_setup.txt";
    const BLOB_TO_KZG_COMMITMENT_TESTS: &str = "tests/blob_to_kzg_commitment/*/*/*";
    const COMPUTE_KZG_PROOF_TESTS: &str = "tests/compute_kzg_proof/*/*/*";
    const COMPUTE_BLOB_KZG_PROOF_TESTS: &str = "tests/compute_blob_kzg_proof/*/*/*";
    const VERIFY_KZG_PROOF_TESTS: &str = "tests/verify_kzg_proof/*/*/*";
    const VERIFY_BLOB_KZG_PROOF_TESTS: &str = "tests/verify_blob_kzg_proof/*/*/*";
    const VERIFY_BLOB_KZG_PROOF_BATCH_TESTS: &str = "tests/verify_blob_kzg_proof_batch/*/*/*";

    fn bytes32_from_u64(n: u64) -> Bytes32 {
        let mut b = [0u8; 32];
        b[24..32].copy_from_slice(&n.to_be_bytes());
        Bytes32::from_bytes(&b).unwrap()
    }

    fn make_nontrivial_blob() -> Blob {
        // Create a deterministic nontrivial evaluation-form polynomial by
        // setting the j-th evaluation to f(j) = j^3 + 7*j + 11 (mod Fr).
        let mut blob_bytes = vec![0u8; BYTES_PER_BLOB];
        for j in 0..FIELD_ELEMENTS_PER_BLOB {
            let jj = j as u64;
            let val = jj
                .saturating_mul(jj)
                .saturating_mul(jj)
                .saturating_add(7 * jj)
                .saturating_add(11);
            let fe = bytes32_from_u64(val);
            let start = j * BYTES_PER_FIELD_ELEMENT;
            blob_bytes[start..start + BYTES_PER_FIELD_ELEMENT].copy_from_slice(&fe.bytes);
        }
        Blob::from_bytes(&blob_bytes).unwrap()
    }

    #[test]
    fn test_multi_kzg_proof_sizes_and_verify() {
        let s = Kzg::load_trusted_setup_file(TRUSTED_SETUP).unwrap();
        let blob = make_nontrivial_blob();
        let commitment = Kzg::blob_to_kzg_commitment(&blob, &s).unwrap();

        let sizes = [1usize, 2, 5, 10];
        let z_values: [u64; 10] = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31];
        for &k in &sizes {
            let zs: Vec<Bytes32> = z_values[..k].iter().map(|&v| bytes32_from_u64(v)).collect();

            // compute multiproof and get ys
            let (proof, ys) = Kzg::compute_multi_kzg_proof(&blob, &zs, &s).unwrap();

            // proof size must be constant 48 bytes regardless of k
            assert_eq!(proof.0.bytes.len(), BYTES_PER_PROOF);

            // verify should pass
            assert!(Kzg::verify_multi_kzg_proof(&commitment, &zs, &ys, &proof, &s).unwrap());

            // tamper one y and ensure verification fails
            let mut ys_bad = ys.clone();
            // flip last byte of first y to change value deterministically
            ys_bad[0].bytes[31] ^= 1;
            assert!(!Kzg::verify_multi_kzg_proof(&commitment, &zs, &ys_bad, &proof, &s).unwrap());
        }
    }

    #[test]
    fn test_multi_kzg_proof_with_domain_points() {
        let s = Kzg::load_trusted_setup_file(TRUSTED_SETUP).unwrap();
        let blob = make_nontrivial_blob();
        let commitment = Kzg::blob_to_kzg_commitment(&blob, &s).unwrap();

        // Pick a few evaluation-domain points (roots of unity) and a couple arbitrary points
        let rous = s.roots_of_unity();
        let mut zs: Vec<Bytes32> = Vec::new();
        // Avoid ω^0 = 1 to keep mix diverse; choose 3 domain points
        zs.push(crate::utils::bytes_from_bls_field(&rous[5]));
        zs.push(crate::utils::bytes_from_bls_field(&rous[123]));
        zs.push(crate::utils::bytes_from_bls_field(&rous[2048]));
        // Add two non-domain points
        zs.push(bytes32_from_u64(2));
        zs.push(bytes32_from_u64(3));

        let (proof, ys) = Kzg::compute_multi_kzg_proof(&blob, &zs, &s).unwrap();
        assert_eq!(proof.0.bytes.len(), BYTES_PER_PROOF);
        assert!(Kzg::verify_multi_kzg_proof(&commitment, &zs, &ys, &proof, &s).unwrap());

        let mut ys_bad = ys.clone();
        ys_bad[1].bytes[31] ^= 1;
        assert!(!Kzg::verify_multi_kzg_proof(&commitment, &zs, &ys_bad, &proof, &s).unwrap());
    }

    #[test]
    fn test_multi_vs_single_at_domain_point() {
        let s = Kzg::load_trusted_setup_file(TRUSTED_SETUP).unwrap();
        let blob = make_nontrivial_blob();
        let commitment = Kzg::blob_to_kzg_commitment(&blob, &s).unwrap();

        // pick one domain point
        let rou = s.roots_of_unity()[100];
        let z = crate::utils::bytes_from_bls_field(&rou);

        let (proof_single, _y) = Kzg::compute_kzg_proof(&blob, &z, &s).unwrap();
        let (proof_multi, ys) = Kzg::compute_multi_kzg_proof(&blob, &[z], &s).unwrap();
        assert_eq!(proof_single.0.bytes, proof_multi.0.bytes);
        assert!(Kzg::verify_multi_kzg_proof(&commitment, &[z], &ys, &proof_multi, &s).unwrap());
    }

    #[test]
    fn test_blob_to_kzg_commitment() {
        let kzg_settings = Kzg::load_trusted_setup_file(TRUSTED_SETUP).unwrap();
        let test_files: Vec<PathBuf> = glob::glob(BLOB_TO_KZG_COMMITMENT_TESTS)
            .unwrap()
            .map(Result::unwrap)
            .collect();
        assert!(!test_files.is_empty());

        for test_file in test_files {
            let yaml_data = fs::read_to_string(test_file).unwrap();
            let test: blob_to_kzg_commitment_test::Test = serde_yaml::from_str(&yaml_data).unwrap();
            let Ok(blob) = test.input.get_blob() else {
                assert!(test.get_output().is_none());
                continue;
            };

            match Kzg::blob_to_kzg_commitment(&blob, &kzg_settings) {
                Ok(res) => assert_eq!(res.0.bytes, test.get_output().unwrap().bytes),
                _ => assert!(test.get_output().is_none()),
            }
        }
    }

    #[test]
    fn test_compute_kzg_proof() {
        let kzg_settings = Kzg::load_trusted_setup_file(TRUSTED_SETUP).unwrap();
        let test_files: Vec<PathBuf> = glob::glob(COMPUTE_KZG_PROOF_TESTS)
            .unwrap()
            .map(Result::unwrap)
            .collect();
        assert!(!test_files.is_empty());

        for test_file in test_files {
            let yaml_data = fs::read_to_string(test_file).unwrap();
            let test: compute_kzg_proof::Test = serde_yaml::from_str(&yaml_data).unwrap();
            let (Ok(blob), Ok(z)) = (test.input.get_blob(), test.input.get_z()) else {
                assert!(test.get_output().is_none());
                continue;
            };

            match Kzg::compute_kzg_proof(&blob, &z, &kzg_settings) {
                Ok((proof, y)) => {
                    assert_eq!(proof.0.bytes, test.get_output().unwrap().0.bytes);
                    assert_eq!(y.bytes, test.get_output().unwrap().1.bytes);
                }
                _ => assert!(test.get_output().is_none()),
            }
        }
    }

    #[test]
    fn test_compute_blob_kzg_proof() {
        let kzg_settings = Kzg::load_trusted_setup_file(TRUSTED_SETUP).unwrap();
        let test_files: Vec<PathBuf> = glob::glob(COMPUTE_BLOB_KZG_PROOF_TESTS)
            .unwrap()
            .map(Result::unwrap)
            .collect();
        assert!(!test_files.is_empty());

        for test_file in test_files {
            let yaml_data = fs::read_to_string(test_file).unwrap();
            let test: compute_blob_kzg_proof::Test = serde_yaml::from_str(&yaml_data).unwrap();
            let (Ok(blob), Ok(commitment)) = (test.input.get_blob(), test.input.get_commitment())
            else {
                assert!(test.get_output().is_none());
                continue;
            };

            match Kzg::compute_blob_kzg_proof(&blob, &KzgCommitment(commitment), &kzg_settings) {
                Ok(res) => assert_eq!(res.0.bytes, test.get_output().unwrap().bytes),

                _ => assert!(test.get_output().is_none()),
            }
        }
    }

    #[test]
    fn test_verify_kzg_proof() {
        let kzg_settings = Kzg::load_trusted_setup_file(TRUSTED_SETUP).unwrap();
        let test_files: Vec<PathBuf> = glob::glob(VERIFY_KZG_PROOF_TESTS)
            .unwrap()
            .map(Result::unwrap)
            .collect();
        assert!(!test_files.is_empty());

        for test_file in test_files {
            let yaml_data = fs::read_to_string(test_file).unwrap();
            let test: test_formats::verify_kzg_proof::Test =
                serde_yaml::from_str(&yaml_data).unwrap();
            let (Ok(commitment), Ok(z), Ok(y), Ok(proof)) = (
                test.input.get_commitment(),
                test.input.get_z(),
                test.input.get_y(),
                test.input.get_proof(),
            ) else {
                assert!(test.get_output().is_none());
                continue;
            };
            match Kzg::verify_kzg_proof(
                &KzgCommitment(commitment),
                &z,
                &y,
                &KzgProof(proof),
                &kzg_settings,
            ) {
                Ok(res) => {
                    assert_eq!(res, test.get_output().unwrap());
                }
                _ => assert!(test.get_output().is_none()),
            }
        }
    }

    #[test]
    fn test_verify_blob_kzg_proof() {
        let kzg_settings = Kzg::load_trusted_setup_file(TRUSTED_SETUP).unwrap();
        let test_files: Vec<PathBuf> = glob::glob(VERIFY_BLOB_KZG_PROOF_TESTS)
            .unwrap()
            .map(Result::unwrap)
            .collect();
        assert!(!test_files.is_empty());

        for test_file in test_files {
            let yaml_data = fs::read_to_string(test_file).unwrap();
            let test: verify_blob_kzg_proof::Test = serde_yaml::from_str(&yaml_data).unwrap();
            let (Ok(blob), Ok(commitment), Ok(proof)) = (
                test.input.get_blob(),
                test.input.get_commitment(),
                test.input.get_proof(),
            ) else {
                assert!(test.get_output().is_none());
                continue;
            };

            match Kzg::verify_blob_kzg_proof(
                &blob,
                &KzgCommitment(commitment),
                &KzgProof(proof),
                &kzg_settings,
            ) {
                Ok(res) => assert_eq!(res, test.get_output().unwrap()),
                _ => assert!(test.get_output().is_none()),
            }
        }
    }

    #[test]
    fn test_verify_blob_kzg_proof_batch() {
        let kzg_settings = Kzg::load_trusted_setup_file(TRUSTED_SETUP).unwrap();
        let test_files: Vec<PathBuf> = glob::glob(VERIFY_BLOB_KZG_PROOF_BATCH_TESTS)
            .unwrap()
            .map(Result::unwrap)
            .collect();
        assert!(!test_files.is_empty());

        for test_file in test_files {
            let yaml_data = fs::read_to_string(&test_file).unwrap();
            let test: verify_blob_kzg_proof_batch::Test = serde_yaml::from_str(&yaml_data).unwrap();
            let (Ok(blobs), Ok(commitments), Ok(proofs)) = (
                test.input.get_blobs(),
                test.input.get_commitments(),
                test.input.get_proofs(),
            ) else {
                assert!(test.get_output().is_none());
                continue;
            };
            match Kzg::verify_blob_kzg_proof_batch(&blobs, &commitments, &proofs, &kzg_settings) {
                Ok(res) => assert_eq!(res, test.get_output().unwrap()),

                _ => assert!(test.get_output().is_none()),
            }
        }
    }
}
