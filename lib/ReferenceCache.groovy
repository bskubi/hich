import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths
import java.security.MessageDigest

/**
 * The reference cache: a folder per FASTA, holding the reference files hich built for it, so
 * that later runs on the same genome find them. A FASTA's folder is named after its content
 * (`<fasta name>-<first 16 hex digits of its SHA-256>`), so a copy of the FASTA elsewhere, or
 * under another run, finds the same folder, and an edited FASTA gets a new one.
 *
 * Hashing a genome takes seconds, so the hash is remembered by path, size and modification
 * time in `<cache>/fingerprints.tsv`, and computed again only when one of them changes.
 */
class ReferenceCache {

    /** The cache used when the reference_cache setting is unset: ~/.hich/references. */
    static String defaultRoot() {
        return "${System.getProperty('user.home')}/.hich/references"
    }

    /** The cache folder for `fasta` under `root`, as a path string; it may not exist yet. */
    static String folder(String root, Path fasta) {
        // Absolute: the copy into the cache runs in a task's own directory. `~` as in a shell.
        def expanded = root == '~' || root.startsWith('~/') ? System.getProperty('user.home') + root.substring(1) : root
        def rootDir = Paths.get(expanded).toAbsolutePath().normalize()
        Files.createDirectories(rootDir)
        def path = fasta.toAbsolutePath().normalize().toString()
        def size = Files.size(fasta)
        def mtime = Files.getLastModifiedTime(fasta).toMillis()
        def memo = rootDir.resolve('fingerprints.tsv')
        String hash = null
        if (Files.exists(memo)) {
            // The last line for this path wins: a FASTA changed in place is appended again.
            memo.eachLine { String line ->
                def f = line.split('\t')
                if (f.size() == 4 && f[0] == path && f[1] == "${size}" && f[2] == "${mtime}")
                    hash = f[3]
            }
        }
        if (hash == null) {
            hash = sha256(fasta)
            memo.toFile() << "${path}\t${size}\t${mtime}\t${hash}\n"
        }
        return rootDir.resolve("${fasta.fileName}-${hash.substring(0, 16)}").toString()
    }

    private static String sha256(Path file) {
        def digest = MessageDigest.getInstance('SHA-256')
        def buffer = new byte[1 << 20]
        Files.newInputStream(file).withCloseable { stream ->
            int n
            while ((n = stream.read(buffer)) > 0)
                digest.update(buffer, 0, n)
        }
        return digest.digest().encodeHex().toString()
    }
}
