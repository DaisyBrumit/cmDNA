package org.daisy;

import java.nio.file.*;

public final class GeneratorTest {
    public static void main(String[] args) throws Exception {
        Path d = Files.createTempDirectory(Path.of(System.getenv().getOrDefault("TMPDIR", "/tmp")), "daisy-test-");
        Path a1=d.resolve("a1.gz"), a2=d.resolve("a2.gz"), b1=d.resolve("b1.gz"), b2=d.resolve("b2.gz");
        RandomReadGenerator.generate(1000, 20260618, 20260619, a1, a2);
        RandomReadGenerator.generate(1000, 20260618, 20260619, b1, b2);
        FastqValidator.validate(1000, a1, a2);
        FastqValidator.require(FastqValidator.sha256(a1).equals(FastqValidator.sha256(b1)), "R1 regeneration differs");
        FastqValidator.require(FastqValidator.sha256(a2).equals(FastqValidator.sha256(b2)), "R2 regeneration differs");
        FastqValidator.require(!FastqValidator.sha256(a1).equals(FastqValidator.sha256(a2)), "mates are not independent");
        System.out.println("GeneratorTest PASS");
    }
}

