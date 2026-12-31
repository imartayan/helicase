#[cfg(feature = "zstd")]
mod tests {
    use helicase::config::*;
    use helicase::*;

    const CONFIG: Config = ParserOptions::default().config();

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

    fn generate_test_fasta(n: usize) -> Vec<u8> {
        let mut data = Vec::new();
        for i in 0..n {
            let rec = format!(">seq_{i}\nACGTACGTACGTNNACGTACGTACGTACGT\n");
            data.extend_from_slice(rec.as_bytes());
        }
        data
    }

    #[test]
    fn test_parallel_fastx_parser_zstd_multiframe_fastq() {
        let chunk1 = generate_test_fastq(1250);
        let chunk2 = generate_test_fastq(1250);
        let chunk3 = generate_test_fastq(1250);
        let chunk4 = generate_test_fastq(1250);

        let mut zst_data = Vec::new();
        for chunk in [&chunk1, &chunk2, &chunk3, &chunk4] {
            let compressed = zstd::bulk::compress(chunk, 1).unwrap();
            zst_data.extend_from_slice(&compressed);
        }

        let temp_file = "/tmp/test_parallel_zstd_multiframe.fastq.zst";
        std::fs::write(temp_file, &zst_data).unwrap();

        for threads in [1, 2, 4, 8] {
            for bypass in [false, true] {
                let (total_records, total_len) =
                    ParallelFastxParser::<CONFIG>::from_file(temp_file)
                        .unwrap()
                        .threads(threads)
                        .bypass_page_cache(bypass)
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
                    total_records, 5000,
                    "Failed at threads={threads} bypass={bypass}"
                );
                assert_eq!(
                    total_len,
                    5000 * 30,
                    "Failed at threads={threads} bypass={bypass}"
                );
            }

            // Verify from_file_mmap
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
                mmap_records, 5000,
                "from_file_mmap failed at threads={threads}"
            );
            assert_eq!(
                mmap_len,
                5000 * 30,
                "from_file_mmap len failed at threads={threads}"
            );
        }

        // Test single-threaded from_file_mmap, from_file and from_reader
        {
            let mut parser = FastxParser::<CONFIG>::from_file_mmap(temp_file).unwrap();
            let mut count = 0;
            let mut len = 0;
            while parser.next().is_some() {
                count += 1;
                len += parser.get_dna_len();
            }
            assert_eq!(count, 5000, "Single-threaded from_file_mmap mismatch");
            assert_eq!(
                len,
                5000 * 30,
                "Single-threaded from_file_mmap len mismatch"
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
            assert_eq!(count, 5000, "Single-threaded from_file mismatch");
            assert_eq!(len, 5000 * 30, "Single-threaded from_file len mismatch");
        }
        {
            let cursor = std::io::Cursor::new(zst_data.clone());
            let mut parser = FastxParser::<CONFIG>::from_reader(cursor).unwrap();
            let mut count = 0;
            let mut len = 0;
            while parser.next().is_some() {
                count += 1;
                len += parser.get_dna_len();
            }
            assert_eq!(count, 5000, "Single-threaded from_reader mismatch");
            assert_eq!(len, 5000 * 30, "Single-threaded from_reader len mismatch");
        }

        let _ = std::fs::remove_file(temp_file);
    }

    #[test]
    fn test_parallel_from_slice_decompresses_zstd_multiframe() {
        let frames: Vec<_> = (0..4)
            .map(|_| zstd::bulk::compress(&generate_test_fastq(500), 1).unwrap())
            .collect();
        let data = frames.concat();
        for threads in [1, 4] {
            let counts = ParallelFastxParser::<CONFIG>::from_slice(&data)
                .threads(threads)
                .for_each_with(
                    || 0,
                    |count, parser| {
                        for event in parser {
                            event?;
                            *count += 1;
                        }
                        Ok(())
                    },
                );
            assert_eq!(counts.unwrap().into_iter().sum::<usize>(), 2000);
        }
    }

    #[test]
    fn test_parallel_fastx_parser_zstd_multiframe_fasta() {
        let chunk1 = generate_test_fasta(1000);
        let chunk2 = generate_test_fasta(1000);
        let chunk3 = generate_test_fasta(1000);

        let mut zst_data = Vec::new();
        for chunk in [&chunk1, &chunk2, &chunk3] {
            let compressed = zstd::bulk::compress(chunk, 1).unwrap();
            zst_data.extend_from_slice(&compressed);
        }

        let temp_file = "/tmp/test_parallel_zstd_multiframe.fasta.zst";
        std::fs::write(temp_file, &zst_data).unwrap();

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

            assert_eq!(total_records, 3000, "Failed at threads={threads}");
            assert_eq!(total_len, 3000 * 30, "Failed at threads={threads}");
        }

        let _ = std::fs::remove_file(temp_file);
    }

    #[test]
    fn test_parallel_fastx_parser_zstd_singleframe() {
        let data = generate_test_fastq(1000);
        let compressed = zstd::bulk::compress(&data, 1).unwrap();

        let temp_file = "/tmp/test_parallel_zstd_singleframe.fastq.zst";
        std::fs::write(temp_file, &compressed).unwrap();

        for threads in [1, 2, 4] {
            for bypass in [false, true] {
                let (total_records, total_len) =
                    ParallelFastxParser::<CONFIG>::from_file(temp_file)
                        .unwrap()
                        .threads(threads)
                        .bypass_page_cache(bypass)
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
                    total_records, 1000,
                    "Failed at threads={threads} bypass={bypass}"
                );
                assert_eq!(
                    total_len,
                    1000 * 30,
                    "Failed at threads={threads} bypass={bypass}"
                );
            }
        }

        let _ = std::fs::remove_file(temp_file);
    }

    #[test]
    fn test_parallel_fastx_parser_zstd_singleframe_decoded_with_threads() {
        // A few MiB in one frame, so that zefiro decodes it with its thread pipeline
        let mut state = 1u64;
        let mut data = Vec::new();
        for i in 0..20_000 {
            data.extend_from_slice(format!("@read_{i}\n").as_bytes());
            for _ in 0..100 {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                data.push(b"ACGT"[(state >> 62) as usize]);
            }
            data.extend_from_slice(b"\n+\n");
            data.extend(std::iter::repeat_n(b'I', 100));
            data.push(b'\n');
        }
        let compressed = zstd::stream::encode_all(&data[..], 3).unwrap();

        let mut serial = (0usize, 0usize);
        let mut parser =
            FastxParser::<CONFIG>::from_reader(std::io::Cursor::new(&compressed)).unwrap();
        while let Some(event) = parser.next() {
            event.unwrap();
            serial.0 += 1;
            serial.1 += parser
                .get_dna_string()
                .iter()
                .map(|&b| b as usize)
                .sum::<usize>();
        }
        assert_eq!(serial.0, 20_000);

        for threads in [2, 3, 4, 8] {
            let (count, sum) =
                ParallelFastxParser::<CONFIG>::from_reader(std::io::Cursor::new(&compressed))
                    .threads(threads)
                    .for_each_with(
                        || (0usize, 0usize),
                        |(count, sum), mut parser| {
                            while let Some(event) = parser.next() {
                                event?;
                                *count += 1;
                                *sum += parser
                                    .get_dna_string()
                                    .iter()
                                    .map(|&b| b as usize)
                                    .sum::<usize>();
                            }
                            Ok(())
                        },
                    )
                    .unwrap()
                    .into_iter()
                    .fold((0, 0), |a, b| (a.0 + b.0, a.1 + b.1));
            assert_eq!((count, sum), serial, "Failed at threads={threads}");
        }
    }

    #[test]
    fn test_parallel_fastx_parser_zstd_records_crossing_frame_boundary() {
        let raw_fastq = generate_test_fastq(3000);

        // Intentionally split raw bytes at arbitrary offsets (e.g. 500 bytes)
        // so that records are cut across frame boundaries.
        let mut zst_data = Vec::new();
        let frame_size = 500;
        let mut offset = 0;
        while offset < raw_fastq.len() {
            let end = (offset + frame_size).min(raw_fastq.len());
            let compressed = zstd::bulk::compress(&raw_fastq[offset..end], 1).unwrap();
            zst_data.extend_from_slice(&compressed);
            offset = end;
        }

        let temp_file = "/tmp/test_parallel_zstd_crossing_fastq.zst";
        std::fs::write(temp_file, &zst_data).unwrap();

        for threads in [1, 2, 4, 8] {
            let mut records: Vec<_> = ParallelFastxParser::<CONFIG>::from_file(temp_file)
                .unwrap()
                .threads(threads)
                .for_each_with(Vec::new, |recs, mut parser| {
                    while let Some(event) = parser.next() {
                        event?;
                        recs.push((
                            parser.get_header().to_vec(),
                            parser.get_dna_string().to_vec(),
                        ));
                    }
                    Ok(())
                })
                .unwrap()
                .into_iter()
                .flatten()
                .collect();

            // The order of the records across threads is not specified
            let seq = b"ACGTACGTACGTNNACGTACGTACGTACGT";
            let mut expected: Vec<_> = (0..3000)
                .map(|i| (format!("read_{i}").into_bytes(), seq.to_vec()))
                .collect();
            records.sort_unstable();
            expected.sort_unstable();
            assert_eq!(records, expected, "Failed at threads={threads}");
        }

        let _ = std::fs::remove_file(temp_file);

        // Same test for FASTA
        let raw_fasta = generate_test_fasta(3000);
        let mut zst_fasta_data = Vec::new();
        let mut offset = 0;
        while offset < raw_fasta.len() {
            let end = (offset + frame_size).min(raw_fasta.len());
            let compressed = zstd::bulk::compress(&raw_fasta[offset..end], 1).unwrap();
            zst_fasta_data.extend_from_slice(&compressed);
            offset = end;
        }

        let temp_fasta_file = "/tmp/test_parallel_zstd_crossing_fasta.zst";
        std::fs::write(temp_fasta_file, &zst_fasta_data).unwrap();

        for threads in [1, 2, 4, 8] {
            let (total_records, total_len) =
                ParallelFastxParser::<CONFIG>::from_file(temp_fasta_file)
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

            assert_eq!(total_records, 3000, "FASTA failed at threads={threads}");
            assert_eq!(total_len, 3000 * 30, "FASTA failed at threads={threads}");
        }

        let _ = std::fs::remove_file(temp_fasta_file);
    }

    #[test]
    fn test_parallel_fastx_parser_zstd_skippable_frames() {
        let chunk1 = generate_test_fastq(1000);
        let chunk2 = generate_test_fastq(1000);

        let c1 = zstd::bulk::compress(&chunk1, 1).unwrap();
        let c2 = zstd::bulk::compress(&chunk2, 1).unwrap();

        // Skippable frame 1: magic 0x184D2A50, len 4, data [1, 2, 3, 4]
        let skip1: [u8; 12] = [
            0x50, 0x2a, 0x4d, 0x18, // magic
            0x04, 0x00, 0x00, 0x00, // payload len
            0x01, 0x02, 0x03, 0x04, // payload
        ];

        // Skippable frame 2: magic 0x184D2A55, len 8, data
        let skip2: [u8; 16] = [
            0x55, 0x2a, 0x4d, 0x18, // magic
            0x08, 0x00, 0x00, 0x00, // payload len
            0xaa, 0xbb, 0xcc, 0xdd, 0xee, 0xff, 0x11, 0x22,
        ];

        // Interleave skippable frames: skip1 + c1 + skip2 + c2
        let mut zst_data = Vec::new();
        zst_data.extend_from_slice(&skip1);
        zst_data.extend_from_slice(&c1);
        zst_data.extend_from_slice(&skip2);
        zst_data.extend_from_slice(&c2);

        let temp_file = "/tmp/test_parallel_zstd_skippable.fastq.zst";
        std::fs::write(temp_file, &zst_data).unwrap();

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
        }

        // Also test single-threaded from_file
        {
            let mut parser = FastxParser::<CONFIG>::from_file(temp_file).unwrap();
            let mut count = 0;
            while parser.next().is_some() {
                count += 1;
            }
            assert_eq!(count, 2000, "Single-threaded with skippable frames failed");
        }

        let _ = std::fs::remove_file(temp_file);
    }

    #[test]
    fn test_parallel_zstd_chunks_inside_frames() {
        // Records of 200 kb in frames of 1 MB: record starts are up to 200 kb into a frame,
        // and most chunk boundaries fall inside a frame
        let bytes = fastx_gen::FastxGen::fasta(20, 200_000)
            .with_seed(9)
            .generate_bytes();
        let mut zst_data = Vec::new();
        for frame in bytes.chunks(1 << 20) {
            zst_data.extend_from_slice(&zstd::bulk::compress(frame, 1).unwrap());
        }
        let path = std::env::temp_dir().join("test_helicase_zstd_chunks_inside_frames.fa.zst");
        std::fs::write(&path, &zst_data).unwrap();

        let mut expected = Vec::new();
        let mut parser = FastxParser::<CONFIG>::from_slice(&bytes).unwrap();
        while let Some(event) = parser.next() {
            event.unwrap();
            expected.push((parser.get_header().to_vec(), parser.get_dna_len()));
        }
        assert_eq!(expected.len(), 20);
        for chunks in [2, 5, 64] {
            let mut records: Vec<_> = ParallelFastxParser::<CONFIG>::from_file(&path)
                .unwrap()
                .threads(4)
                .chunks(chunks)
                .for_each_with(Vec::new, |records, mut parser| {
                    while let Some(event) = parser.next() {
                        event?;
                        records.push((parser.get_header().to_vec(), parser.get_dna_len()));
                    }
                    Ok(())
                })
                .unwrap()
                .into_iter()
                .flatten()
                .collect();
            records.sort_unstable();
            let mut expected = expected.clone();
            expected.sort_unstable();
            assert_eq!(records, expected, "{chunks} chunks");
        }
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn test_parallel_fastx_parser_zstd_single_frame_after_skippable() {
        // Output of pzstd on a small file
        let mut zst_data = vec![0x50, 0x2a, 0x4d, 0x18, 4, 0, 0, 0, 1, 2, 3, 4];
        zst_data.extend(zstd::bulk::compress(&generate_test_fastq(100), 1).unwrap());
        let path = std::env::temp_dir().join("test_helicase_zstd_skippable_single.fastq.zst");
        std::fs::write(&path, &zst_data).unwrap();
        for mmap in [false, true] {
            let parser = if mmap {
                ParallelFastxParser::<CONFIG>::from_file_mmap(&path)
            } else {
                ParallelFastxParser::<CONFIG>::from_file(&path)
            };
            let count: usize = parser
                .unwrap()
                .threads(4)
                .for_each_with(
                    || 0,
                    |count, parser| {
                        for event in parser {
                            event?;
                            *count += 1;
                        }
                        Ok(())
                    },
                )
                .unwrap()
                .into_iter()
                .sum();
            assert_eq!(count, 100, "mmap={mmap}");
        }
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn test_parallel_zstd_trailing_garbage_matches_single_thread() {
        let mut zst_data = Vec::new();
        for _ in 0..4 {
            zst_data.extend(zstd::bulk::compress(&generate_test_fastq(500), 1).unwrap());
        }
        zst_data.extend_from_slice(&[1, 2, 3, 4, 5, 6, 7]);
        let path = std::env::temp_dir().join("test_helicase_zstd_trailing_garbage.fastq.zst");
        std::fs::write(&path, &zst_data).unwrap();
        let count = |threads, mmap| {
            let parser = if mmap {
                ParallelFastxParser::<CONFIG>::from_file_mmap(&path)
            } else {
                ParallelFastxParser::<CONFIG>::from_file(&path)
            };
            let counts = parser.unwrap().threads(threads).for_each_with(
                || 0,
                |count, parser| {
                    for event in parser {
                        event?;
                        *count += 1;
                    }
                    Ok(())
                },
            );
            counts.map(|counts| counts.into_iter().sum::<usize>()).ok()
        };
        let single = count(1, false);
        assert!(single.is_none_or(|n| n == 2000));
        for mmap in [false, true] {
            assert_eq!(count(4, mmap), single, "mmap={mmap}");
        }
        let _ = std::fs::remove_file(path);
    }
}
