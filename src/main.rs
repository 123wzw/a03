use clap::{Parser, Subcommand};
use rayon::prelude::*;
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read, Write};
use std::path::PathBuf;
use std::process::Command;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

#[derive(Parser, Debug)]
#[command(author, version, about, long_about = None)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand, Debug)]
enum Commands {
    #[command(about = "Analyze K-mer frequencies and output top results")]
    Analyze {
        #[arg(short, long)]
        input: PathBuf,

        #[arg(short, long, default_value_t = 11)]
        k: usize,

        #[arg(short, long, default_value_t = 10)]
        top: usize,

        #[arg(short, long, default_value_t = 4)]
        threads: usize,
    },
    
    #[command(about = "Generate K-mer frequency distribution visualization")]
    Plot {
        #[arg(short, long)]
        input: PathBuf,

        #[arg(short, long, default_value_t = 11)]
        k: usize,

        #[arg(short, long, default_value_t = 4)]
        threads: usize,

        #[arg(short, long, default_value = "kmer_distribution")]
        output: String,

        #[arg(long, help = "Only generate CSV, skip gnuplot")]
        csv_only: bool,

        #[arg(long, help = "Number of bins for histogram", default_value_t = 50)]
        bins: usize,
    },
}

#[inline(always)]
fn encode_base(base: u8) -> Option<u64> {
    match base {
        b'A' | b'a' => Some(0),
        b'T' | b't' => Some(1),
        b'G' | b'g' => Some(2),
        b'C' | b'c' => Some(3),
        _ => None,
    }
}

#[inline(always)]
fn is_standard_base(base: u8) -> bool {
    matches!(base, b'A' | b'T' | b'G' | b'C' | b'a' | b't' | b'g' | b'c')
}

fn decode_kmer(mut encoded: u64, k: usize) -> String {
    let mut result = Vec::with_capacity(k);
    let mask = if k >= 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    encoded &= mask;
    
    for i in (0..k).rev() {
        let bits = (encoded >> (2 * i)) & 0b11;
        let base = match bits {
            0 => b'A',
            1 => b'T',
            2 => b'G',
            3 => b'C',
            _ => b'N',
        };
        result.push(base);
    }
    String::from_utf8(result).unwrap_or_else(|_| "N".repeat(k))
}

fn read_fasta_sequence(path: &PathBuf) -> io::Result<(Vec<u8>, u64, u64)> {
    let mut file = File::open(path)?;
    let mut buffer = Vec::new();
    file.read_to_end(&mut buffer)?;

    let mut sequence = Vec::with_capacity(buffer.len());
    let mut in_header = true;
    let mut standard_count = 0u64;
    let mut degenerate_count = 0u64;

    for &byte in &buffer {
        if byte == b'>' {
            in_header = true;
        } else if in_header && (byte == b'\n' || byte == b'\r') {
            in_header = false;
        } else if !in_header {
            match byte {
                b'A' | b'a' => {
                    sequence.push(b'A');
                    standard_count += 1;
                }
                b'T' | b't' => {
                    sequence.push(b'T');
                    standard_count += 1;
                }
                b'G' | b'g' => {
                    sequence.push(b'G');
                    standard_count += 1;
                }
                b'C' | b'c' => {
                    sequence.push(b'C');
                    standard_count += 1;
                }
                b'N' | b'n' | b'Y' | b'y' | b'R' | b'r' | b'W' | b'w' | 
                b'S' | b's' | b'M' | b'm' | b'K' | b'k' | b'B' | b'b' | 
                b'D' | b'd' | b'H' | b'h' | b'V' | b'v' => {
                    sequence.push(b'N');
                    degenerate_count += 1;
                }
                b'\n' | b'\r' | b' ' | b'\t' => {}
                _ => {
                    sequence.push(b'N');
                    degenerate_count += 1;
                }
            }
        }
    }

    Ok((sequence, standard_count, degenerate_count))
}

fn count_kmers_chunk(
    sequence: &[u8], 
    k: usize, 
    start: usize, 
    end: usize,
    skipped_counter: &AtomicU64
) -> HashMap<u64, u32> {
    let mut counts = HashMap::new();
    let local_end = (end - k + 1).min(sequence.len() - k + 1);
    let mut skipped = 0u64;
    
    if k <= 32 {
        for i in start..local_end {
            let kmer = &sequence[i..i + k];
            match encode_kmer(kmer) {
                Some(encoded) => {
                    *counts.entry(encoded).or_insert(0) += 1;
                }
                None => {
                    skipped += 1;
                }
            }
        }
    } else {
        for i in start..local_end {
            let kmer = &sequence[i..i + k];
            match encode_kmer_long(kmer) {
                Some(encoded) => {
                    *counts.entry(encoded).or_insert(0) += 1;
                }
                None => {
                    skipped += 1;
                }
            }
        }
    }
    
    skipped_counter.fetch_add(skipped, Ordering::Relaxed);
    counts
}

#[inline]
fn encode_kmer(kmer: &[u8]) -> Option<u64> {
    let mut encoded = 0u64;
    for &base in kmer {
        let bits = encode_base(base)?;
        encoded = (encoded << 2) | bits;
    }
    Some(encoded)
}

fn encode_kmer_long(kmer: &[u8]) -> Option<u64> {
    encode_kmer(kmer)
}

fn merge_counts(mut total: HashMap<u64, u32>, chunk: HashMap<u64, u32>) -> HashMap<u64, u32> {
    for (kmer, count) in chunk {
        *total.entry(kmer).or_insert(0) += count;
    }
    total
}

fn count_kmers(sequence: Arc<Vec<u8>>, k: usize, threads: usize) -> (HashMap<u64, u32>, u64, u64) {
    let skipped_kmers = Arc::new(AtomicU64::new(0));
    
    let chunk_size = (sequence.len() + threads - 1) / threads;
    let chunk_starts: Vec<usize> = (0..threads)
        .map(|i| i * chunk_size)
        .collect();

    let counts: HashMap<u64, u32> = chunk_starts
        .par_iter()
        .map(|&start| {
            let end = start + chunk_size + k - 1;
            count_kmers_chunk(&sequence, k, start, end, &skipped_kmers)
        })
        .reduce(HashMap::new, merge_counts);

    let skipped = skipped_kmers.load(Ordering::Relaxed);
    let total_possible = sequence.len().saturating_sub(k - 1).max(0) as u64;
    
    (counts, total_possible, skipped)
}

fn compute_histogram(counts: &HashMap<u64, u32>, bins: usize) -> Vec<(f64, f64, f64, f64)> {
    if counts.is_empty() {
        return Vec::new();
    }
    
    let min_count = *counts.values().min().unwrap() as f64;
    let max_count = *counts.values().max().unwrap() as f64;
    
    if min_count == max_count {
        return vec![(min_count, max_count, counts.len() as f64, 1.0)];
    }
    
    let bin_width = (max_count - min_count) / bins as f64;
    let mut histogram = vec![0u64; bins];
    
    for &count in counts.values() {
        let count_f = count as f64;
        let mut bin_idx = ((count_f - min_count) / bin_width) as usize;
        if bin_idx >= bins {
            bin_idx = bins - 1;
        }
        histogram[bin_idx] += 1;
    }
    
    let total = counts.len() as f64;
    histogram
        .iter()
        .enumerate()
        .map(|(i, &c)| {
            let bin_start = min_count + i as f64 * bin_width;
            let bin_end = bin_start + bin_width;
            let density = c as f64 / total;
            (bin_start, bin_end, c as f64, density)
        })
        .collect()
}

fn write_csv(output_base: &str, histogram: &[(f64, f64, f64, f64)]) -> io::Result<String> {
    let csv_path = format!("{}.csv", output_base);
    let mut file = File::create(&csv_path)?;
    
    writeln!(file, "bin_start,bin_end,count,density")?;
    for &(start, end, count, density) in histogram {
        writeln!(file, "{:.2},{:.2},{:.0},{:.6}", start, end, count, density)?;
    }
    
    println!("CSV file written to: {}", csv_path);
    Ok(csv_path)
}

fn write_gnuplot_script(output_base: &str, k: usize) -> io::Result<String> {
    let script_path = format!("{}.gp", output_base);
    let mut file = File::create(&script_path)?;
    let csv_file = format!("{}.csv", output_base);
    
    writeln!(file, "set terminal pngcairo enhanced font 'Verdana,10' size 800,600")?;
    writeln!(file, "set output '{}.png'", output_base)?;
    writeln!(file, "set title '{}-mer Frequency Distribution (Log Scale)'", k)?;
    writeln!(file, "set xlabel 'K-mer Count'")?;
    writeln!(file, "set ylabel 'Number of K-mers (log10)'")?;
    writeln!(file, "set grid")?;
    writeln!(file, "set style data boxes")?;
    writeln!(file, "set style fill solid 0.7")?;
    writeln!(file, "set boxwidth 0.8 relative")?;
    writeln!(file, "set key on")?;
    writeln!(file, "set logscale y")?;
    writeln!(file, "set datafile separator comma")?;
    writeln!(file, "")?;
    writeln!(file, "plot '{}' using (($1+$2)/2):3:($2-$1) with boxes lc rgb '#4CAF50' title 'Frequency', \\", csv_file)?;
    writeln!(file, "     '' using (($1+$2)/2):4 smooth csplines lw 2 lc rgb '#FF5722' title 'Density'")?;
    
    Ok(script_path)
}

fn run_gnuplot(script_path: &str, output_base: &str) -> io::Result<()> {
    println!("Generating plot with gnuplot...");
    
    let status = Command::new("gnuplot")
        .arg(script_path)
        .status();
    
    match status {
        Ok(s) if s.success() => {
            println!("Plot generated successfully: {}.png", output_base);
            Ok(())
        }
        Ok(s) => {
            eprintln!("gnuplot exited with status: {}", s);
            eprintln!("You can still use the CSV file to plot with other tools.");
            Ok(())
        }
        Err(e) => {
            eprintln!("Failed to run gnuplot: {}", e);
            eprintln!("Make sure gnuplot is installed and in your PATH.");
            eprintln!("You can still use the CSV file to plot with other tools.");
            Ok(())
        }
    }
}

fn generate_plot(
    input: PathBuf,
    k: usize,
    threads: usize,
    output_base: String,
    csv_only: bool,
    bins: usize,
) -> io::Result<()> {
    if k > 32 {
        eprintln!("Warning: K > 32 may have hash collisions due to u64 encoding");
    }

    if k == 0 {
        eprintln!("Error: K-mer size must be greater than 0");
        std::process::exit(1);
    }

    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()
        .unwrap();

    println!("Reading FASTA file...");
    let (sequence, standard_count, degenerate_count) = read_fasta_sequence(&input)?;
    let sequence = Arc::new(sequence);
    
    println!("Sequence length: {} bases", sequence.len());
    println!("Standard bases (A/T/G/C): {}", standard_count);
    println!("Degenerate/unknown bases: {}", degenerate_count);

    if sequence.len() < k {
        eprintln!("Error: Sequence length ({}) is smaller than K-mer size ({})", sequence.len(), k);
        std::process::exit(1);
    }

    println!("Counting {}-mers using {} threads...", k, threads);
    let (counts, total_possible, skipped) = count_kmers(sequence.clone(), k, threads);
    let processed = total_possible - skipped;
    
    println!("Found {} unique {}-mers", counts.len(), k);
    println!("Processed {}/{} valid K-mers ({} skipped due to non-standard bases)", 
             processed, total_possible, skipped);

    if counts.is_empty() {
        println!("\nNo valid K-mers found. The sequence may contain too many non-standard bases.");
        return Ok(());
    }

    println!("\nComputing histogram with {} bins...", bins);
    let histogram = compute_histogram(&counts, bins);
    
    println!("Writing CSV file...");
    write_csv(&output_base, &histogram)?;
    
    if !csv_only {
        write_gnuplot_script(&output_base, k)?;
        run_gnuplot(&format!("{}.gp", output_base), &output_base)?;
    }

    println!("\nDone! You can visualize the CSV data with:");
    println!("- Excel/Google Sheets: import the CSV and create a scatter plot");
    println!("- Python: use matplotlib with log scale");
    println!("- R: use ggplot2");

    Ok(())
}

fn analyze(
    input: PathBuf,
    k: usize,
    top: usize,
    threads: usize,
) -> io::Result<()> {
    if k > 32 {
        eprintln!("Warning: K > 32 may have hash collisions due to u64 encoding");
    }

    if k == 0 {
        eprintln!("Error: K-mer size must be greater than 0");
        std::process::exit(1);
    }

    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()
        .unwrap();

    println!("Reading FASTA file...");
    let (sequence, standard_count, degenerate_count) = read_fasta_sequence(&input)?;
    let sequence = Arc::new(sequence);
    
    println!("Sequence length: {} bases", sequence.len());
    println!("Standard bases (A/T/G/C): {}", standard_count);
    println!("Degenerate/unknown bases: {}", degenerate_count);

    if sequence.len() < k {
        eprintln!("Error: Sequence length ({}) is smaller than K-mer size ({})", sequence.len(), k);
        std::process::exit(1);
    }

    println!("Counting {}-mers using {} threads...", k, threads);
    let (counts, total_possible, skipped) = count_kmers(sequence.clone(), k, threads);
    let processed = total_possible - skipped;
    
    println!("Found {} unique {}-mers", counts.len(), k);
    println!("Processed {}/{} valid K-mers ({} skipped due to non-standard bases)", 
             processed, total_possible, skipped);

    if counts.is_empty() {
        println!("\nNo valid K-mers found. The sequence may contain too many non-standard bases.");
        return Ok(());
    }

    let mut sorted_counts: Vec<_> = counts.into_iter().collect();
    sorted_counts.par_sort_unstable_by(|a, b| b.1.cmp(&a.1));

    println!("\nTop {} most frequent {}-mers:", top.min(sorted_counts.len()), k);
    println!("{:-<20}{:-<10}", "K-mer", "Count");
    for (i, (encoded_kmer, count)) in sorted_counts.iter().take(top).enumerate() {
        let kmer_str = decode_kmer(*encoded_kmer, k);
        println!("{:2}. {:15} {:>10}", i + 1, kmer_str, count);
    }

    Ok(())
}

fn main() -> io::Result<()> {
    let cli = Cli::parse();

    match cli.command {
        Commands::Analyze { input, k, top, threads } => {
            analyze(input, k, top, threads)
        }
        Commands::Plot { input, k, threads, output, csv_only, bins } => {
            generate_plot(input, k, threads, output, csv_only, bins)
        }
    }
}
