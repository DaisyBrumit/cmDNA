package org.daisy;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.random.RandomGenerator;
import java.util.random.RandomGeneratorFactory;
import java.util.zip.GZIPOutputStream;

/** Streams deterministic independent paired-end reads directly to gzip FASTQ files. */
public final class RandomReadGenerator {
    public static final String RNG = "L64X128MixRandom";
    private static final byte[] BASES = {'A', 'T', 'G', 'C'};

    private RandomReadGenerator() {}

    public static void main(String[] args) throws Exception {
        if (args.length != 5) {
            System.err.println("Usage: RandomReadGenerator <pairs> <r1-seed> <r2-seed> <r1.fastq.gz> <r2.fastq.gz>");
            System.exit(2);
        }
        long pairs = Long.parseLong(args[0]);
        long seed1 = Long.parseLong(args[1]);
        long seed2 = Long.parseLong(args[2]);
        generate(pairs, seed1, seed2, Path.of(args[3]), Path.of(args[4]));
    }

    public static void generate(long pairs, long seed1, long seed2, Path r1Path, Path r2Path) throws IOException {
        if (pairs < 0) throw new IllegalArgumentException("pairs must be nonnegative");
        Files.createDirectories(r1Path.toAbsolutePath().getParent());
        Files.createDirectories(r2Path.toAbsolutePath().getParent());
        RandomGenerator r1 = RandomGeneratorFactory.<RandomGenerator>of(RNG).create(seed1);
        RandomGenerator r2 = RandomGeneratorFactory.<RandomGenerator>of(RNG).create(seed2);
        try (OutputStream o1 = gzip(r1Path); OutputStream o2 = gzip(r2Path)) {
            for (long i = 1; i <= pairs; i++) {
                writeRead(o1, r1, i, 1);
                writeRead(o2, r2, i, 2);
            }
        }
        System.out.printf("Generated %,d pairs using %s; R1 seed=%d, R2 seed=%d%n", pairs, RNG, seed1, seed2);
    }

    private static OutputStream gzip(Path path) throws IOException {
        return new BufferedOutputStream(new GZIPOutputStream(Files.newOutputStream(path), 1 << 20), 1 << 20);
    }

    private static void writeRead(OutputStream out, RandomGenerator rng, long index, int mate) throws IOException {
        int len = sampleLength(rng);
        String id = String.format("@sim_%07d/%d\n", index, mate);
        out.write(id.getBytes(StandardCharsets.US_ASCII));
        byte[] sequence = new byte[len];
        for (int i = 0; i < len; i++) sequence[i] = sampleBase(rng);
        out.write(sequence);
        out.write('\n');
        out.write('+');
        out.write('\n');
        for (int i = 0; i < len; i++) out.write('I');
        out.write('\n');
    }

    static int sampleLength(RandomGenerator rng) {
        double e = -10.7 * Math.log1p(-rng.nextDouble());
        return Math.min(150, Math.max(50, (int) Math.round(150.0 - e)));
    }

    static byte sampleBase(RandomGenerator rng) {
        double x = rng.nextDouble();
        if (x < 0.271) return BASES[0];
        if (x < 0.542) return BASES[1];
        if (x < 0.771) return BASES[2];
        return BASES[3];
    }
}

