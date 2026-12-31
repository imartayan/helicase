#[cfg(feature = "gz")]
mod tests {
    use flate2::Compression;
    use flate2::write::GzEncoder;
    use helicase::config::*;
    use helicase::*;
    use std::io::Write;

    const CONFIG: Config = ParserOptions::default().config();

    // Encodes each chunk as a gzip block with the BGZF extra field.
    fn encode_bgzf(chunks: &[&[u8]]) -> Vec<u8> {
        let mut bgzf_data = Vec::new();
        for chunk in chunks {
            let mut block_data = Vec::new();
            let mut encoder = flate2::GzBuilder::new()
                .extra([b'B', b'C', 2, 0, 0, 0])
                .write(&mut block_data, flate2::Compression::fast());
            encoder.write_all(chunk).unwrap();
            encoder.finish().unwrap();
            // Update BSIZE in header
            let bsize = (block_data.len() - 1) as u16;
            block_data[16..18].copy_from_slice(&bsize.to_le_bytes());
            bgzf_data.extend_from_slice(&block_data);
        }
        bgzf_data
    }

    fn generate_test_fastq(n: usize) -> Vec<u8> {
        let mut data = Vec::new();
        for i in 0..n {
            let rec = format!(
                "@read_{i}\nACGTACGTACGTNNACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"
            );
            data.extend_from_slice(rec.as_bytes());
        }
        data
    }

    #[test]
    fn test_parallel_fastx_parser_sirocco_standard_gzip() {
        let original = generate_test_fastq(5000);
        let mut gz_data = Vec::new();
        {
            let mut encoder = GzEncoder::new(&mut gz_data, Compression::default());
            encoder.write_all(&original).unwrap();
            encoder.finish().unwrap();
        }

        let temp_file = "/tmp/test_parallel_sirocco_standard.fastq.gz";
        std::fs::write(temp_file, &gz_data).unwrap();

        for threads in [1, 2, 4] {
            let (total_records, total_len) = ParallelFastxParser::<CONFIG>::from_file(temp_file)
                .unwrap()
                .threads(threads)
                .for_each_with(
                    || (0, 0),
                    |(count, len), mut parser| {
                        while let Some(event) = parser.next() {
                            event?;
                            *count += 1;
                            *len += parser.get_dna_len();
                        }
                        Ok(())
                    },
                )
                .unwrap()
                .into_iter()
                .fold((0, 0), |a, b| (a.0 + b.0, a.1 + b.1));

            assert_eq!(total_records, 5000, "Failed at threads={threads}");
            assert_eq!(total_len, 5000 * 30, "Failed at threads={threads}");
        }

        // Test single-threaded ReaderInput and FileInput with standard gzip
        {
            let mut parser = FastxParser::<CONFIG>::from_file(temp_file).unwrap();
            let mut count = 0;
            let mut len = 0;
            while parser.next().is_some() {
                count += 1;
                len += parser.get_dna_len();
            }
            assert_eq!(
                count, 5000,
                "Single-threaded from_file standard gzip mismatch"
            );
            assert_eq!(
                len,
                5000 * 30,
                "Single-threaded from_file standard gzip len mismatch"
            );
        }
        {
            let cursor = std::io::Cursor::new(gz_data.clone());
            let mut parser = FastxParser::<CONFIG>::from_reader(cursor).unwrap();
            let mut count = 0;
            let mut len = 0;
            while parser.next().is_some() {
                count += 1;
                len += parser.get_dna_len();
            }
            assert_eq!(
                count, 5000,
                "Single-threaded from_reader standard gzip mismatch"
            );
            assert_eq!(
                len,
                5000 * 30,
                "Single-threaded from_reader standard gzip len mismatch"
            );
        }
    }

    #[test]
    fn test_parallel_fastx_parser_sirocco_bgzf() {
        // Construct a synthetic multi-block BGZF file
        let chunk1 = generate_test_fastq(1000);
        let chunk2 = generate_test_fastq(1000);

        let bgzf_data = encode_bgzf(&[&chunk1, &chunk2]);

        let temp_file = "/tmp/test_parallel_sirocco_bgzf.fastq.gz";
        std::fs::write(temp_file, &bgzf_data).unwrap();

        for threads in [1, 2, 4] {
            let (total_records, total_len) = ParallelFastxParser::<CONFIG>::from_file(temp_file)
                .unwrap()
                .threads(threads)
                .for_each_with(
                    || (0, 0),
                    |(count, len), mut parser| {
                        while let Some(event) = parser.next() {
                            event?;
                            *count += 1;
                            *len += parser.get_dna_len();
                        }
                        Ok(())
                    },
                )
                .unwrap()
                .into_iter()
                .fold((0, 0), |a, b| (a.0 + b.0, a.1 + b.1));

            assert_eq!(total_records, 2000, "Failed at threads={threads}");
            assert_eq!(total_len, 2000 * 30, "Failed at threads={threads}");

            // Verify from_file_mmap on BGZF
            let (mmap_records, mmap_len) = ParallelFastxParser::<CONFIG>::from_file_mmap(temp_file)
                .unwrap()
                .threads(threads)
                .for_each_with(
                    || (0, 0),
                    |(count, len), mut parser| {
                        while let Some(event) = parser.next() {
                            event?;
                            *count += 1;
                            *len += parser.get_dna_len();
                        }
                        Ok(())
                    },
                )
                .unwrap()
                .into_iter()
                .fold((0, 0), |a, b| (a.0 + b.0, a.1 + b.1));

            assert_eq!(
                mmap_records, 2000,
                "from_file_mmap failed at threads={threads}"
            );
            assert_eq!(
                mmap_len,
                2000 * 30,
                "from_file_mmap len failed at threads={threads}"
            );
        }

        // Test single-threaded ReaderInput, FileInput, and from_file_mmap with BGZF multi-block data
        {
            let mut parser = FastxParser::<CONFIG>::from_file_mmap(temp_file).unwrap();
            let mut count = 0;
            let mut len = 0;
            while parser.next().is_some() {
                count += 1;
                len += parser.get_dna_len();
            }
            assert_eq!(count, 2000, "Single-threaded from_file_mmap BGZF mismatch");
            assert_eq!(
                len,
                2000 * 30,
                "Single-threaded from_file_mmap BGZF len mismatch"
            );
        }
        {
            let mut parser = FastxParser::<CONFIG>::from_file(temp_file).unwrap();
            let mut count = 0;
            let mut len = 0;
            while parser.next().is_some() {
                count += 1;
                len += parser.get_dna_len();
            }
            assert_eq!(count, 2000, "Single-threaded from_file BGZF mismatch");
            assert_eq!(
                len,
                2000 * 30,
                "Single-threaded from_file BGZF len mismatch"
            );
        }
        {
            let cursor = std::io::Cursor::new(bgzf_data);
            let mut parser = FastxParser::<CONFIG>::from_reader(cursor).unwrap();
            let mut count = 0;
            let mut len = 0;
            while parser.next().is_some() {
                count += 1;
                len += parser.get_dna_len();
            }
            assert_eq!(count, 2000, "Single-threaded from_reader BGZF mismatch");
            assert_eq!(
                len,
                2000 * 30,
                "Single-threaded from_reader BGZF len mismatch"
            );
        }
    }

    #[test]
    fn test_parallel_bgzf_custom_chunks() {
        use std::sync::atomic::{AtomicUsize, Ordering};

        let block = generate_test_fastq(1000);
        let mut blocks = vec![&block[..]; 8];
        let without_eof = encode_bgzf(&blocks);
        blocks.push(b"");
        let path = std::env::temp_dir().join("test_helicase_bgzf_chunks.fastq.gz");
        // Without the EOF marker, the input is still split into chunks
        for (data, chunks, expected) in [
            (encode_bgzf(&blocks), None, 2),
            (encode_bgzf(&blocks), Some(3), 3),
            (encode_bgzf(&blocks), Some(100), 9),
            (without_eof, Some(3), 3),
        ] {
            std::fs::write(&path, &data).unwrap();
            let parser = ParallelFastxParser::<CONFIG>::from_file(&path)
                .unwrap()
                .threads(2);
            let parser = match chunks {
                Some(n) => parser.chunks(n),
                None => parser,
            };
            let calls = AtomicUsize::new(0);
            parser
                .for_each(|_| {
                    calls.fetch_add(1, Ordering::Relaxed);
                })
                .unwrap();
            assert_eq!(calls.into_inner(), expected, "chunks({chunks:?})");
        }
        let _ = std::fs::remove_file(path);
    }

    fn count_records(parser: ParallelFastxParser<CONFIG>) -> usize {
        let counts = parser.for_each_with(
            || 0,
            |count, parser| {
                for event in parser {
                    event?;
                    *count += 1;
                }
                Ok(())
            },
        );
        counts.unwrap().into_iter().sum()
    }

    #[test]
    fn test_parallel_bgzf_corrupt_first_block_is_an_error() {
        let chunks = [
            &generate_test_fastq(1000)[..],
            &generate_test_fastq(1000),
            b"",
        ];
        let file = encode_bgzf(&chunks);
        // A truncated first block must not make the first chunk skip to the next block, a BSIZE
        // shorter than the block trailer must not panic
        let bsize = u16::from_le_bytes([file[16], file[17]]);
        for (bsize, mmap) in [
            (bsize - 100, false),
            (bsize - 100, true),
            (0, false),
            (2, true),
        ] {
            let mut file = file.clone();
            file[16..18].copy_from_slice(&bsize.to_le_bytes());
            let path = std::env::temp_dir().join("test_helicase_bgzf_corrupt_first_block.fastq.gz");
            std::fs::write(&path, file).unwrap();
            let parser = if mmap {
                ParallelFastxParser::<CONFIG>::from_file_mmap(&path)
            } else {
                ParallelFastxParser::<CONFIG>::from_file(&path)
            };
            let res = parser.unwrap().threads(4).for_each_with(
                || (),
                |_, parser| {
                    for event in parser {
                        event?;
                    }
                    Ok(())
                },
            );
            assert!(res.is_err(), "bsize={bsize} mmap={mmap}");
            let _ = std::fs::remove_file(path);
        }
    }

    #[test]
    fn test_parallel_bgzf_concatenated_files() {
        // Each file ends with an empty block, the BGZF EOF marker
        let file = encode_bgzf(&[&generate_test_fastq(1000), &generate_test_fastq(1000), b""]);
        let path = std::env::temp_dir().join("test_helicase_bgzf_concatenated.fastq.gz");
        std::fs::write(&path, [file.clone(), file].concat()).unwrap();
        for threads in [1, 4] {
            for mmap in [false, true] {
                let parser = if mmap {
                    ParallelFastxParser::<CONFIG>::from_file_mmap(&path)
                } else {
                    ParallelFastxParser::<CONFIG>::from_file(&path)
                };
                let count = count_records(parser.unwrap().threads(threads));
                assert_eq!(count, 4000, "threads={threads} mmap={mmap}");
            }
        }
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn test_parallel_bgzf_followed_by_plain_gzip() {
        let mut data = encode_bgzf(&[&generate_test_fastq(1000), &generate_test_fastq(1000), b""]);
        let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
        encoder.write_all(&generate_test_fastq(1000)).unwrap();
        data.extend(encoder.finish().unwrap());
        let path = std::env::temp_dir().join("test_helicase_bgzf_then_gzip.fastq.gz");
        std::fs::write(&path, &data).unwrap();
        for threads in [1, 4] {
            for mmap in [false, true] {
                let parser = if mmap {
                    ParallelFastxParser::<CONFIG>::from_file_mmap(&path)
                } else {
                    ParallelFastxParser::<CONFIG>::from_file(&path)
                };
                let count = count_records(parser.unwrap().threads(threads));
                assert_eq!(count, 3000, "threads={threads} mmap={mmap}");
            }
        }
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn test_parallel_bgzf_larger_than_read_window() {
        // About 1 MB compressed in 70 blocks, records cross block boundaries. With 1 Mbp
        // records, most chunks hold no record start. The file is removed and written again
        // between datasets: the file cached by the calling thread must not be reused.
        for (records, len) in [(4000, 1000), (4, 1_000_000)] {
            let bytes = fastx_gen::FastxGen::fasta(records, len)
                .with_seed(3)
                .generate_bytes();
            let mut blocks: Vec<&[u8]> = bytes.chunks(60_000).collect();
            let without_eof = encode_bgzf(&blocks);
            blocks.push(b"");
            let path = std::env::temp_dir().join("test_helicase_bgzf_large.fa.gz");
            // The EOF marker is optional
            for data in [encode_bgzf(&blocks), without_eof] {
                std::fs::write(&path, &data).unwrap();
                for chunks in [3, 7, 64] {
                    let count = count_records(
                        ParallelFastxParser::<CONFIG>::from_slice(&data)
                            .threads(4)
                            .chunks(chunks),
                    );
                    assert_eq!(count, records, "chunks={chunks} slice");
                    for (mmap, bypass) in [(false, false), (true, false), (false, true)] {
                        let parser = if mmap {
                            ParallelFastxParser::<CONFIG>::from_file_mmap(&path)
                        } else {
                            ParallelFastxParser::<CONFIG>::from_file(&path)
                        };
                        let parser = parser.unwrap().threads(4).chunks(chunks);
                        let count = count_records(parser.bypass_page_cache(bypass));
                        assert_eq!(
                            count, records,
                            "chunks={chunks} mmap={mmap} bypass={bypass}"
                        );
                    }
                }
            }
            let _ = std::fs::remove_file(path);
        }
    }

    #[test]
    fn test_parallel_bgzf_truncated_is_an_error() {
        let mut data = encode_bgzf(&[&generate_test_fastq(1000), &generate_test_fastq(1000)]);
        data.truncate(data.len() - 10);
        let res = ParallelFastxParser::<CONFIG>::from_slice(&data)
            .threads(4)
            .for_each_with(
                || (),
                |_, parser| {
                    for event in parser {
                        event?;
                    }
                    Ok(())
                },
            );
        assert!(res.is_err());
    }

    #[test]
    fn test_parallel_bgzf_with_plain_gzip_in_the_middle() {
        let bgzf = encode_bgzf(&[&generate_test_fastq(1000), &generate_test_fastq(1000), b""]);
        let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
        encoder.write_all(&generate_test_fastq(1000)).unwrap();
        let data = [bgzf.clone(), encoder.finish().unwrap(), bgzf].concat();
        let path = std::env::temp_dir().join("test_helicase_bgzf_gzip_bgzf.fastq.gz");
        std::fs::write(&path, &data).unwrap();
        for mmap in [false, true] {
            let parser = if mmap {
                ParallelFastxParser::<CONFIG>::from_file_mmap(&path)
            } else {
                ParallelFastxParser::<CONFIG>::from_file(&path)
            };
            let counts = parser.unwrap().threads(4).for_each_with(
                || 0,
                |count, parser| {
                    for event in parser {
                        event?;
                        *count += 1;
                    }
                    Ok(())
                },
            );
            assert!(counts.is_err(), "mmap={mmap}");
        }
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn test_parallel_from_slice_decompresses_bgzf() {
        let data = encode_bgzf(&[&generate_test_fastq(1000), &generate_test_fastq(1000), b""]);
        for threads in [1, 4] {
            let parser = ParallelFastxParser::<CONFIG>::from_slice(&data).threads(threads);
            assert_eq!(count_records(parser), 2000, "threads={threads}");
        }
    }

    #[test]
    fn test_parallel_plain_gzip_sources_and_errors() {
        let fastq = generate_test_fastq(5000);
        let encode_gz = |bytes: &[u8]| {
            let mut enc = GzEncoder::new(Vec::new(), Compression::fast());
            enc.write_all(bytes).unwrap();
            enc.finish().unwrap()
        };
        let single = encode_gz(&fastq);
        let concat = [single.clone(), encode_gz(&generate_test_fastq(2000))].concat();
        let path = std::env::temp_dir().join("test_helicase_parallel_plain_gzip.fastq.gz");

        for (data, expected) in [(&single, 5000), (&concat, 7000)] {
            std::fs::write(&path, data).unwrap();
            for threads in [1, 4] {
                assert_eq!(
                    count_records(ParallelFastxParser::<CONFIG>::from_slice(data).threads(threads)),
                    expected
                );
                assert_eq!(
                    count_records(
                        ParallelFastxParser::<CONFIG>::from_file(&path)
                            .unwrap()
                            .threads(threads)
                    ),
                    expected
                );
                assert_eq!(
                    count_records(
                        ParallelFastxParser::<CONFIG>::from_file_mmap(&path)
                            .unwrap()
                            .threads(threads)
                    ),
                    expected
                );
            }
        }

        // Corrupted CRC32 trailer and truncated stream must error on parallel gzip
        let mut bad_crc = single.clone();
        let crc_pos = bad_crc.len() - 8;
        bad_crc[crc_pos] ^= 0xFF;
        let mut truncated = single;
        truncated.truncate(truncated.len() - 10);

        for (bad, expect_checksum) in [(&bad_crc, true), (&truncated, false)] {
            std::fs::write(&path, bad).unwrap();
            for parser in [
                ParallelFastxParser::<CONFIG>::from_slice(bad).threads(4),
                ParallelFastxParser::<CONFIG>::from_file(&path)
                    .unwrap()
                    .threads(4),
                ParallelFastxParser::<CONFIG>::from_file_mmap(&path)
                    .unwrap()
                    .threads(4),
            ] {
                let err = parser
                    .for_each(|p| {
                        for e in p {
                            e?;
                        }
                        Ok(())
                    })
                    .unwrap_err();
                if expect_checksum {
                    let msg = err.to_string().to_lowercase();
                    assert!(
                        msg.contains("crc32")
                            || msg.contains("checksum")
                            || msg.contains("corrupt"),
                        "{msg}"
                    );
                }
            }
        }
        let _ = std::fs::remove_file(path);
    }
}
