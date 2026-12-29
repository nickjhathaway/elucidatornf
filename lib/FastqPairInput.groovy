import java.nio.file.Files
import java.nio.file.Path

/**
 * The --input_fastq_dir of the WGS, species screen and RNA-seq workflows, checked before anything runs:
 * without this a mistyped directory is a run that does nothing and succeeds.
 */
class FastqPairInput {

    // what those workflows give fromFilePairs, under --input_fastq_dir
    static final String GLOB = '*_{R,}{1,2}*.{fq,fastq}.gz'

    /** @param fileFn nextflow's file(), which lists the matches of a glob. Returns the problems found. */
    static List<String> errors(def inputDir, Closure fileFn) {
        def dir = inputDir.toString()
        def isGlob = dir ==~ /.*[*?{\[].*/
        if (!isGlob && !Files.isDirectory(fileFn(dir) as Path)) {
            return ["--input_fastq_dir is not a directory: ${dir}".toString()]
        }
        def found = [fileFn("${dir}/${GLOB}".toString())].flatten().findAll { f -> f != null }
        return found ? [] : [("no paired fastqs directly in --input_fastq_dir ${dir}: they have to be named " +
            "<sample>_R1.fastq.gz and <sample>_R2.fastq.gz, or _1/_2 and .fq.gz").toString()]
    }
}
