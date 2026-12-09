package org.daisy;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Validates paired FASTQ structure, synchronization, bases, lengths, GC, and pilot distribution. */
public final class FastqValidator {
    private FastqValidator() {}
    record Summary(long pairs, long bases, long gc, long[] lengths) {}

    public static void main(String[] args) throws Exception {
        if (args.length != 3 && args.length != 5) {
            System.err.println("Usage: FastqValidator <expected-pairs> <r1.fastq.gz> <r2.fastq.gz> [<gc> <length-scale>]");
            System.exit(2);
        }
        Summary s = validate(Long.parseLong(args[0]), Path.of(args[1]), Path.of(args[2]));
        double mean = Arrays.stream(s.lengths).sum() / (double) s.lengths.length;
        double gc = s.gc / (double) s.bases;
        System.out.printf(Locale.ROOT, "pairs=%d reads=%d bases=%d mean_length=%.6f gc=%.8f%n",
                s.pairs, s.lengths.length, s.bases, mean, gc);
        // Broad but meaningful pilot gates; sampling SE is far smaller than these limits.
        if (args.length == 3) {   // UNCC's original gates (GC 0.458, length scale 10.7)
            require(Math.abs(gc - 0.458) <= 0.002, "GC outside 0.458 +/- 0.002");
            require(mean >= 138.5 && mean <= 141.0, "mean length outside [138.5, 141.0]");
        } else {                  // cmDNA: gates for the given GC target and length scale
            double target = Double.parseDouble(args[3]);
            double expected = expectedMeanLength(Double.parseDouble(args[4]));
            System.out.printf(Locale.ROOT, "expected gc=%.4f mean_length=%.3f%n", target, expected);
            require(Math.abs(gc - target) <= 0.002, "GC outside " + args[3] + " +/- 0.002");
            require(Math.abs(mean - expected) <= 1.0, String.format(Locale.ROOT, "mean length outside %.3f +/- 1.0", expected));
        }
        long at150 = Arrays.stream(s.lengths).filter(v -> v == 150).count();
        require(at150 > 0, "length distribution has no reads at 150");
        require(Arrays.stream(s.lengths).anyMatch(v -> v < 100), "length distribution lacks left tail below 100");
        System.out.println("FASTQ validation PASS");
    }

    /** Mean of min(150, max(50, round(150 - E))), E ~ Exp(scale): 139.305 for UNCC's 10.7. */
    static double expectedMeanLength(double scale) {
        java.util.function.DoubleUnaryOperator cdf = e -> e <= 0 ? 0.0 : -Math.expm1(-e / scale);
        double m = 150 * cdf.applyAsDouble(0.5);                       // round(150 - E) >= 150
        for (int k = 51; k < 150; k++) m += k * (cdf.applyAsDouble(150.5 - k) - cdf.applyAsDouble(149.5 - k));
        return m + 50 * (1 - cdf.applyAsDouble(99.5));                 // round(150 - E) <= 50
    }

    static Summary validate(long expectedPairs, Path r1, Path r2) throws IOException {
        long pairs = 0, bases = 0, gc = 0;
        long[] lengths = new long[Math.toIntExact(expectedPairs * 2)];
        try (BufferedReader a = reader(r1); BufferedReader b = reader(r2)) {
            while (true) {
                String[] x = record(a); String[] y = record(b);
                if (x == null || y == null) {
                    require(x == null && y == null, "mates contain different record counts");
                    break;
                }
                pairs++;
                require(x[0].equals(String.format("@sim_%07d/1", pairs)), "invalid R1 identifier at pair " + pairs);
                require(y[0].equals(String.format("@sim_%07d/2", pairs)), "invalid R2 identifier at pair " + pairs);
                require(x[0].substring(0, x[0].length()-2).equals(y[0].substring(0, y[0].length()-2)), "unsynchronized mates");
                for (String[] z : List.of(x, y)) {
                    require(z[2].equals("+"), "invalid plus line at pair " + pairs);
                    require(z[1].length() == z[3].length(), "sequence/quality length mismatch at pair " + pairs);
                    require(z[1].length() >= 50 && z[1].length() <= 150, "length outside [50,150]");
                    require(z[3].chars().allMatch(c -> c == 'I'), "quality contains a non-I character");
                    require(z[1].chars().allMatch(c -> c=='A'||c=='T'||c=='G'||c=='C'), "invalid base or N present");
                    lengths[(int)((pairs-1)*2 + (z == y ? 1 : 0))] = z[1].length();
                    bases += z[1].length();
                    gc += z[1].chars().filter(c -> c == 'G' || c == 'C').count();
                }
            }
        }
        require(pairs == expectedPairs, "expected " + expectedPairs + " pairs, observed " + pairs);
        return new Summary(pairs, bases, gc, lengths);
    }

    static String sha256(Path p) throws Exception {
        MessageDigest md = MessageDigest.getInstance("SHA-256");
        try (InputStream in = Files.newInputStream(p)) { in.transferTo(new DigestOutputStream(OutputStream.nullOutputStream(), md)); }
        return HexFormat.of().formatHex(md.digest());
    }
    private static BufferedReader reader(Path p) throws IOException {
        return new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(p), 1 << 20), StandardCharsets.US_ASCII), 1 << 20);
    }
    private static String[] record(BufferedReader r) throws IOException {
        String h = r.readLine();
        if (h == null) return null;
        String s = r.readLine(), p = r.readLine(), q = r.readLine();
        require(s != null && p != null && q != null, "truncated FASTQ record");
        return new String[]{h,s,p,q};
    }
    static void require(boolean condition, String message) { if (!condition) throw new IllegalStateException(message); }
}
