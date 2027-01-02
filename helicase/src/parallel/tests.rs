use super::*;
use fastx_gen::FastxGen;
use std::io::Cursor;

const CONFIG: Config = crate::ParserOptions::default().config();

fn count(mut parser: FastxParser<'_, CONFIG>) -> Result<(usize, usize)> {
    let (mut records, mut len) = (0, 0);
    while let Some(event) = parser.next() {
        event?;
        records += 1;
        // Length and byte sum, to catch bases left over from reused buffers
        len += parser
            .get_dna_string()
            .iter()
            .map(|&b| b as usize + 1)
            .sum::<usize>();
    }
    Ok((records, len))
}

fn count_parallel(parser: ParallelFastxParser<'_, CONFIG>) -> Result<(usize, usize)> {
    let counts = parser.for_each_with(
        || (0, 0),
        |acc, p| {
            let (records, len) = count(p)?;
            *acc = (acc.0 + records, acc.1 + len);
            Ok(())
        },
    )?;
    Ok(counts
        .into_iter()
        .fold((0, 0), |a, b| (a.0 + b.0, a.1 + b.1)))
}

fn count_stream(input: &[u8], threads: usize, chunk_len: usize) -> Result<(usize, usize)> {
    let mut parser =
        ParallelFastxParser::<CONFIG>::from_reader(Cursor::new(input)).threads(threads);
    parser.max_chunk_len = chunk_len;
    count_parallel(parser)
}

#[test]
fn stream_chunks_match_sequential() {
    for gen_records in [FastxGen::fasta, FastxGen::fastq] {
        let records = |n, len| gen_records(n, len).with_seed(len as u64).generate_bytes();
        // Records much longer than the chunks, at the start, in the middle and at the end
        let lens = [
            (1, 20_000),
            (300, 50),
            (1, 50_000),
            (2, 30_000),
            (100, 10),
            (1, 40_000),
        ];
        let mut input: Vec<u8> = lens.iter().flat_map(|&(n, len)| records(n, len)).collect();
        if input[0] == b'>' {
            input.extend(gen_records(3, 30_000).with_wrap(60).generate_bytes());
        }
        let expected = count(FastxParser::from_slice(&input).unwrap()).unwrap();
        for threads in [1, 3] {
            for chunk_len in [100, 4096] {
                let res = count_stream(&input, threads, chunk_len).unwrap();
                assert_eq!(res, expected, "{threads} threads, chunks of {chunk_len}");
            }
        }
    }
    assert_eq!(count_stream(b"", 2, 100).unwrap(), (0, 0));
}

#[test]
fn long_records_split_once() {
    let path = std::env::temp_dir().join("helicase_long_records_split_once");
    for gen_records in [FastxGen::fasta, FastxGen::fastq] {
        let records = |n, len| gen_records(n, len).with_seed(len as u64).generate_bytes();
        // Most chunks hold no record start, some cuts fall in the short records
        let lens = [(2, 300_000), (50, 100), (1, 200_000), (3, 100_000)];
        let mut input: Vec<u8> = lens.iter().flat_map(|&(n, len)| records(n, len)).collect();
        let wrapped = gen_records(4, 200_000).with_wrap(60).generate_bytes();
        if input[0] == b'>' {
            input.extend(wrapped);
        }
        let expected = count(FastxParser::from_slice(&input).unwrap()).unwrap();
        std::fs::write(&path, &input).unwrap();
        for threads in [1, 3, 8] {
            for chunks in [2, 7, 64] {
                let id = format!("{threads} threads, {chunks} chunks");
                let parser = ParallelFastxParser::<CONFIG>::from_slice(&input);
                let res = count_parallel(parser.threads(threads).chunks(chunks)).unwrap();
                assert_eq!(res, expected, "slice, {id}");
                for bypass in [false, true] {
                    let parser = ParallelFastxParser::<CONFIG>::from_file(&path).unwrap();
                    let parser = parser
                        .threads(threads)
                        .chunks(chunks)
                        .bypass_page_cache(bypass);
                    assert_eq!(
                        count_parallel(parser).unwrap(),
                        expected,
                        "file {bypass}, {id}"
                    );
                }
            }
        }
    }
    let _ = std::fs::remove_file(path);
}

#[test]
fn stream_skips_unread_long_records() {
    let input = [(1, 50_000), (300, 50), (2, 20_000), (100, 10)]
        .iter()
        .flat_map(|&(n, len)| FastxGen::fasta(n, len).with_wrap(60).generate_bytes())
        .collect::<Vec<u8>>();
    // Workers that do not read their chunk get the same chunks as workers that do
    let num_chunks = |read: bool| {
        let mut parser = ParallelFastxParser::<CONFIG>::from_reader(Cursor::new(&input)).threads(3);
        parser.max_chunk_len = 1000;
        let calls = parser.for_each_with(
            || 0,
            |calls, p| {
                *calls += 1;
                if read {
                    count(p)?;
                }
                Ok(())
            },
        );
        calls.unwrap().into_iter().sum::<usize>()
    };
    assert_eq!(num_chunks(false), num_chunks(true));
}

#[test]
fn stream_stops_on_error() {
    let input = FastxGen::fasta(1000, 100).generate_bytes();
    let mut parser = ParallelFastxParser::<CONFIG>::from_reader(Cursor::new(&input)).threads(2);
    parser.max_chunk_len = 100;
    let res = parser.for_each(|_| Err("".into()));
    assert!(res.is_err());
    assert!(count_stream(b"xyz\n".repeat(100).as_slice(), 2, 100).is_err());
}

#[cfg(feature = "gz")]
fn gz_compress(bytes: &[u8]) -> Vec<u8> {
    use std::io::Write;
    let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    enc.write_all(bytes).unwrap();
    enc.finish().unwrap()
}

#[cfg(feature = "gz")]
#[test]
fn gzip_chunks_match_sequential() {
    for gen_records in [FastxGen::fasta, FastxGen::fastq] {
        let records = |n, len| gen_records(n, len).with_seed(len as u64).generate_bytes();
        let lens = [
            (1, 20_000),
            (300, 50),
            (1, 50_000),
            (2, 30_000),
            (100, 10),
            (1, 40_000),
        ];
        let input: Vec<u8> = lens.iter().flat_map(|&(n, len)| records(n, len)).collect();
        let expected = count(FastxParser::from_slice(&input).unwrap()).unwrap();
        let gz = gz_compress(&input);
        for threads in [1, 3] {
            for chunk_len in [100, 4096] {
                let mut parser = ParallelFastxParser::<CONFIG>::from_slice(&gz).threads(threads);
                parser.max_chunk_len = chunk_len;
                let counts = parser
                    .for_each_with(
                        || (0, 0),
                        |acc, p| {
                            let (records, len) = count(p)?;
                            *acc = (acc.0 + records, acc.1 + len);
                            Ok(())
                        },
                    )
                    .unwrap();
                let res = counts
                    .into_iter()
                    .fold((0, 0), |a, b| (a.0 + b.0, a.1 + b.1));
                assert_eq!(res, expected, "{threads} threads, chunks of {chunk_len}");
            }
        }
        let path = std::env::temp_dir().join("helicase_gzip_chunks_match_sequential.gz");
        std::fs::write(&path, &gz).unwrap();
        for threads in [1, 3] {
            let parser = ParallelFastxParser::<CONFIG>::from_file(&path).unwrap();
            let res = count_parallel(parser.threads(threads).bypass_page_cache(true)).unwrap();
            assert_eq!(res, expected, "file, {threads} threads");
        }
        let _ = std::fs::remove_file(path);
    }
    let empty_gz = gz_compress(b"");
    let counts = ParallelFastxParser::<CONFIG>::from_slice(&empty_gz)
        .threads(2)
        .for_each_with(
            || 0,
            |acc, p| {
                *acc += count(p)?.0;
                Ok(())
            },
        )
        .unwrap();
    assert_eq!(counts.into_iter().sum::<usize>(), 0);
}

#[cfg(feature = "gz")]
#[test]
fn gzip_stops_on_error() {
    let gz = gz_compress(&FastxGen::fasta(1000, 100).generate_bytes());
    let mut parser = ParallelFastxParser::<CONFIG>::from_slice(&gz).threads(2);
    parser.max_chunk_len = 100;
    let err = parser.for_each(|_| Err("stop".into())).unwrap_err();
    assert!(err.to_string().contains("stop"), "{err}");

    let bad_fastx = gz_compress(&b"xyz\n".repeat(200));
    let mut parser = ParallelFastxParser::<CONFIG>::from_slice(&bad_fastx).threads(2);
    parser.max_chunk_len = 100;
    let err = parser
        .for_each(|p| {
            for e in p {
                e?;
            }
            Ok(())
        })
        .unwrap_err();
    assert!(matches!(err.kind(), ErrorKind::InvalidRecordStart { .. }));
}

#[test]
fn thread_file_follows_path() {
    let dir = std::env::temp_dir();
    let (a, b) = (
        dir.join("helicase_thread_file_a"),
        dir.join("helicase_thread_file_b"),
    );
    std::fs::write(&a, b"a").unwrap();
    std::fs::write(&b, b"b").unwrap();
    for (path, expected) in [(&a, b'a'), (&b, b'b'), (&a, b'a')] {
        let mut byte = [0];
        with_thread_file(path, false, |file, _| {
            file.seek(SeekFrom::Start(0))?;
            Ok(file.read_exact(&mut byte)?)
        })
        .unwrap();
        assert_eq!(byte[0], expected);
    }
    let _ = std::fs::remove_file(a);
    let _ = std::fs::remove_file(b);
}

#[test]
#[cfg(unix)]
fn direct_reads_match_file() {
    let path = std::env::temp_dir().join("helicase_direct_reads");
    let data: Vec<u8> = (0..2 * DIRECT_READ_LEN + 777)
        .map(|i| (i % 251) as u8)
        .collect();
    std::fs::write(&path, &data).unwrap();
    let (file, _) = open_file(&path, true).unwrap();
    let mut direct_buf = Vec::new();
    for pos in [
        0,
        1,
        DIRECT_ALIGN - 1,
        DIRECT_ALIGN + 3,
        DIRECT_READ_LEN - 5,
        data.len() - 10,
        data.len(),
    ] {
        let mut read = Vec::new();
        let mut reader = FileReader::new(&file, pos as u64, true);
        assert_eq!(reader.read(&mut []).unwrap(), 0);
        reader.read_to_end(&mut read).unwrap();
        assert!(read == data[pos..], "FileReader pos {pos}");

        let mut buf_read = Vec::new();
        let mut buf_reader = DirectBufReader::new(&file, pos as u64, u64::MAX, &mut direct_buf);
        assert_eq!(buf_reader.read(&mut []).unwrap(), 0);
        buf_reader.read_to_end(&mut buf_read).unwrap();
        assert!(buf_read == data[pos..], "DirectBufReader pos {pos}");

        let end = (pos + DIRECT_READ_LEN + 123).min(data.len());
        let mut sub_read = Vec::new();
        let mut sub_reader = DirectBufReader::new(&file, pos as u64, end as u64, &mut direct_buf);
        let mut small = [0u8; 4099];
        loop {
            let n = sub_reader.read(&mut small).unwrap();
            if n == 0 {
                break;
            }
            sub_read.extend_from_slice(&small[..n]);
        }
        assert!(sub_read == data[pos..end], "DirectBufReader {pos}..{end}");
    }
    let _ = std::fs::remove_file(path);
}
