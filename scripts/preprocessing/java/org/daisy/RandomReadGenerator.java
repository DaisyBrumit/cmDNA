package org.daisy;

import java.io.*;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.random.RandomGenerator;
import java.util.random.RandomGeneratorFactory;
import java.util.zip.GZIPOutputStream;

/**
 * Streams deterministic independent paired-end reads directly to gzip FASTQ files.
 *
 * cmDNA change (config 1.6.0): the GC target and the read-length scale, fixed at 0.458 and 10.7
 * in UNCC's original, are optional arguments. With five arguments, or with "0.458 10.7", the
 * output is byte-identical to UNCC's: base thresholds are computed in exact decimal arithmetic,
 * so 0.458 gives the same doubles as UNCC's literals 0.271, 0.542 and 0.771.
 */
public final class RandomReadGenerator {
    public static final String RNG = "L64X128MixRandom";
    public static final String DEFAULT_GC = "0.458";
    public static final String DEFAULT_LENGTH_SCALE = "10.7";
    private static final byte[] BASES = {'A', 'T', 'G', 'C'};

    /** p(A) = p(T) = (1 - gc)/2, p(G) = p(C) = gc/2; length = min(150, max(50, round(150 - E))), E ~ Exp(scale). */
    record Params(double tA, double tT, double tG, double scale, String gcText, String scaleText) {
        static Params of(String gc, String scale) {
            BigDecimal g = new BigDecimal(gc), one = BigDecimal.ONE, two = BigDecimal.valueOf(2);
            if (g.signum() <= 0 || g.compareTo(one) >= 0) throw new IllegalArgumentException("gc must be in (0, 1): " + gc);
            double sc = Double.parseDouble(scale);
            if (!(sc > 0)) throw new IllegalArgumentException("length scale must be positive: " + scale);
            return new Params(one.subtract(g).divide(two).doubleValue(),   // A below this
                              one.subtract(g).doubleValue(),               // T below this
                              one.subtract(g.divide(two)).doubleValue(),   // G below this, else C
                              sc, gc, scale);
        }
    }

    private RandomReadGenerator() {}

    public static void main(String[] args) throws Exception {
        if (args.length != 5 && args.length != 7) {
            System.err.println("Usage: RandomReadGenerator <pairs> <r1-seed> <r2-seed> <r1.fastq.gz> <r2.fastq.gz> [<gc> <length-scale>]");
            System.err.println("       defaults: gc " + DEFAULT_GC + ", length scale " + DEFAULT_LENGTH_SCALE + " (UNCC's July 2026 reads)");
            System.exit(2);
        }
        long pairs = Long.parseLong(args[0]);
        long seed1 = Long.parseLong(args[1]);
        long seed2 = Long.parseLong(args[2]);
        Params p = args.length == 7 ? Params.of(args[5], args[6]) : Params.of(DEFAULT_GC, DEFAULT_LENGTH_SCALE);
        generate(pairs, seed1, seed2, Path.of(args[3]), Path.of(args[4]), p);
    }

    public static void generate(long pairs, long seed1, long seed2, Path r1Path, Path r2Path) throws IOException {
        generate(pairs, seed1, seed2, r1Path, r2Path, Params.of(DEFAULT_GC, DEFAULT_LENGTH_SCALE));
    }

    public static void generate(long pairs, long seed1, long seed2, Path r1Path, Path r2Path, Params p) throws IOException {
        if (pairs < 0) throw new IllegalArgumentException("pairs must be nonnegative");
        Files.createDirectories(r1Path.toAbsolutePath().getParent());
        Files.createDirectories(r2Path.toAbsolutePath().getParent());
        RandomGenerator r1 = RandomGeneratorFactory.<RandomGenerator>of(RNG).create(seed1);
        RandomGenerator r2 = RandomGeneratorFactory.<RandomGenerator>of(RNG).create(seed2);
        try (OutputStream o1 = gzip(r1Path); OutputStream o2 = gzip(r2Path)) {
            for (long i = 1; i <= pairs; i++) {
                writeRead(o1, r1, i, 1, p);
                writeRead(o2, r2, i, 2, p);
            }
        }
        System.out.printf("Generated %,d pairs using %s; R1 seed=%d, R2 seed=%d; GC %s, length scale %s%n",
                pairs, RNG, seed1, seed2, p.gcText(), p.scaleText());
    }

    private static OutputStream gzip(Path path) throws IOException {
        return new BufferedOutputStream(new GZIPOutputStream(Files.newOutputStream(path), 1 << 20), 1 << 20);
    }

    private static void writeRead(OutputStream out, RandomGenerator rng, long index, int mate, Params p) throws IOException {
        int len = sampleLength(rng, p);
        String id = String.format("@sim_%07d/%d\n", index, mate);
        out.write(id.getBytes(StandardCharsets.US_ASCII));
        byte[] sequence = new byte[len];
        for (int i = 0; i < len; i++) sequence[i] = sampleBase(rng, p);
        out.write(sequence);
        out.write('\n');
        out.write('+');
        out.write('\n');
        for (int i = 0; i < len; i++) out.write('I');
        out.write('\n');
    }

    static int sampleLength(RandomGenerator rng, Params p) {
        double e = -p.scale() * Math.log1p(-rng.nextDouble());
        return Math.min(150, Math.max(50, (int) Math.round(150.0 - e)));
    }

    static byte sampleBase(RandomGenerator rng, Params p) {
        double x = rng.nextDouble();
        if (x < p.tA()) return BASES[0];
        if (x < p.tT()) return BASES[1];
        if (x < p.tG()) return BASES[2];
        return BASES[3];
    }
}

