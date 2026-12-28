#!/usr/bin/env python3
"""Small cases for 3GZ in a terminal: options, output files, VCF, summary, exit codes, file names in every language.
    python3 tests/command_cases.py [--engine COMMAND]"""
import json
import os
import random
import re
import stat
import subprocess
import sys
import tempfile

import built
import run_tests as T

ENGINE = built.options(__doc__).engine
ROOT = built.ROOT
RANDOM = random.Random(3)
failed = 0


def check(name, good, info=""):
    global failed
    failed += not good
    print(("PASS  " if good else "FAIL  ") + name + ("" if good else f"   {info!r}"), flush=True)


def run(*arguments, **more):
    done = subprocess.run([*ENGINE, *arguments], capture_output=True, timeout=300, stdin=subprocess.DEVNULL, **more)
    return done.returncode, done.stdout.decode("utf-8").replace("\r\n", "\n"), done.stderr.decode("utf-8").replace("\r\n", "\n")


def refused(name, words, *arguments, **more):
    code, out, err = run(*arguments, **more)
    check(name, code == 2 and err.startswith("ERROR ") and err.count("\n") == 1 and words in err and not out, (code, out[:100], err[:300]))


def write(path, *contigs, encoding="utf-8"):
    with open(path, "w", encoding=encoding, newline="\n") as file:
        for name, sequence in contigs:
            file.write(f">{name}\n{sequence}\n")
    return path


def read(path):
    with open(path, encoding="utf-8", newline="") as file:
        return file.read()


def main():
    dna = lambda n: "".join(RANDOM.choice("ACGT") for _ in range(n))
    with tempfile.TemporaryDirectory(prefix="3GZ test ") as folder:
        at = lambda name: os.path.join(folder, name)
        g = dna(12000)
        change = lambda s, p: s[:p] + "ACGT"[("ACGT".index(s[p]) + 1) % 4] + s[p + 1:]
        # B: the first base is missing, a SNP at 3001, 3 extra bases after 5000, 2 bases missing at 7001; and a second contig
        first, second = g[:9000], g[9000:]
        b1 = change(first, 3000)
        b1 = b1[1:5000] + "GATTACA" + b1[5000:7000] + b1[7004:]
        a = write(at("a.fna"), ("chr", first), ("plasmid", second))
        b = write(at("b.fna"), ("chr", b1), ("plasmid", second))
        c = write(at("c.fna"), ("chr", change(first, 100)), ("plasmid", second))

        # ---- help and version
        code, out, err = run("--help")
        options = ["--reads-a", "--reads-b", "--reads-c", "--example", "--html", "--tsv", "--vcf", "--json", "--threads", "--quiet", "--help", "--version"]
        check("--help names every option", code == 0 and not err and all(x in out for x in options), (code, err, out))
        version = re.search(r'VERSION = "([^"]+)"', read(os.path.join(ROOT, "engine", "settings.hpp")))[1]
        check("--version", run("--version") == (0, f"3GZ - Trio Genome Zoom, version {version}\n", ""), run("--version"))

        # ---- wrong options: exit code 2 and one clear line
        for number in ("0", "257", "-2", "two", "1.5", "99999999999999999999", ""):
            refused(f"--threads {number!r} is refused", "1 to 256", a, b, "--threads", number)
        refused("--threads without a number", "must follow", a, b, "--threads")
        refused("an unknown option", "does not exist", a, b, "--fast")
        refused("the example with other files", "own genomes", a, "--example")
        refused("one genome", "", a)
        refused("four genomes", "", a, b, c, a)

        # ---- normal use
        before = set(os.listdir(folder))
        code, out, err = run(a, b, "--threads", "3", "--json", at("r.json"), "--tsv", at("r"), "--vcf", at("r"), "--html", at("r.html"))
        made = set(os.listdir(folder)) - before
        check("two genomes: exit code 0, and all files", code == 0 and not err and made == {"r.json", "r.html", "r.AB.vcf", *(f"r.{x}.tsv" for x in ("variants", "blocks", "segments", "proteins", "summary"))}, (code, err, made))
        lines = out.split("\n")
        want = json.loads(read(at("r.json")))["conclusion"]
        check("the printed answer: the conclusion, one line for the pair, and the checksum", len(lines) == 4 and lines[0] == want["headline"] and lines[1].startswith(f"A and B: {want['pairs']['AB']['verdict']}. ANI ")
              and "; 1 SNP; 2 indels below 50 bases; 0 structural differences; AAI " in lines[1] and re.fullmatch("digest [0-9a-f]{64}", lines[2]), out)
        code, quiet, err = run(a, b, "--quiet", "--threads", "1", "--json", at("q.json"))
        check("--quiet prints nothing", (code, quiet, err) == (0, "", ""), (code, quiet, err))
        check("the same bytes with 1 and with 3 threads", read(at("q.json")) == read(at("r.json")))
        check("the lines of all text files end with one line feed", all("\r" not in read(at(x)) and read(at(x)).endswith("\n") for x in made))
        html = read(at("r.html"))
        digest = lines[2].split()[-1]
        check("the report is complete, and loads nothing", html.startswith("<!DOCTYPE html>") and html.endswith("</html>\n") and digest in html
              and not re.search(r"<(script|link|img|iframe)[^>]+(src|href)=[\"'](?!data:)", html), html[:200])
        strange = {**os.environ, "LC_ALL": "de_DE.UTF-8", "LANG": "de_DE.UTF-8", "TZ": "Pacific/Auckland"}
        run(a, b, "--json", at("de.json"), env=strange)
        check("another language and time zone: the same bytes", read(at("de.json")) == read(at("r.json")))

        # ---- VCF and summary
        result = T.Run(0, "", json.loads(read(at("r.json"))), *(T.read_table(at(f"r.{x}.tsv"), y) for x, y in (("variants", T.P.VAR_COLS), ("blocks", T.P.BLOCK_COLS), ("segments", T.P.SEG_COLS))), folder)
        records, lengths = T.read_vcf(at("r.AB.vcf"))
        check("VCF: contigs and lengths", lengths == {"chr": 9000, "plasmid": 3000}, lengths)
        got = [(contig, pos, len(ref), len(alt), info["TYPE"]) for contig, pos, ref, alt, info in records]
        want = [("chr", 3001, 1, 1, "SNP"), ("INS", 1, 8), ("DEL", 5, 1)]
        check("VCF: one SNP, one insertion of 7 bases, one deletion of 4 bases", len(got) == 3 and got[0] == want[0] and [(t, r, x) for _, _, r, x, t in got[1:]] == want[1:], got)
        for name in ("r.AB.vcf", "r.variants.tsv", "r.blocks.tsv", "r.segments.tsv", "r.summary.tsv"):
            os.replace(at(name), at("t" + name[1:]))        # the names that the checks of run_tests.py read
        genomes = [("chr", first), ("plasmid", second)], [("chr", b1), ("plasmid", second)]
        for name, test in (("VCF: A + VCF = B", lambda: T.check_vcf(result, "AB", *genomes)), ("summary.tsv = results.json", lambda: T.check_summary(result, "AB"))):
            try:
                problem = "" if test() else "no answer"
            except T.Fail as error:
                problem = str(error)
            check(name, not problem, problem)

        # a change at the first base of a contig: VCF then takes the base after the change
        x = write(at("x.fna"), ("c", "ACGT" + g[:5000]))
        y = write(at("y.fna"), ("c", g[:5000]))
        code, _, err = run(x, y, "--vcf", at("edge"), "--tsv", at("edge"))
        check("extra bases at the start of a contig: no crash, a correct VCF file", code == 0 and T.read_vcf(at("edge.AB.vcf"))[1] == {"c": 5004}, err)

        # ---- three genomes, and names that VCF does not allow
        odd = write(at("odd.fna"), ("a,b<c>=1 title", first), ("*star", second))
        code, _, err = run(odd, b, c, "--vcf", at("three"), "--tsv", at("three"), "--json", at("three.json"))
        check("three genomes: three VCF files", code == 0 and all(os.path.exists(at(f"three.{p}.vcf")) for p in ("AB", "AC", "BC")), err)
        names = T.read_vcf(at("three.AB.vcf"))[1]
        check("VCF: no forbidden letters in the names of contigs", len(names) == 2 and not any(set(n) & set("<>,\"' ") or n[0] in "*=" for n in names), names)
        far = write(at("far.fna"), ("far", dna(12000)))
        code, out, err = run(a, far, "--vcf", at("far"), "--json", at("far.json"))
        check("genomes without any similarity: no SNPs, an empty VCF file", code == 0 and "\nA and B: Too different to compare base by base. ANI not given; aligned 0% of A, 0% of B; AAI " in out and "SNP" not in out and T.read_vcf(at("far.AB.vcf"))[0] == []
              and json.loads(read(at("far.json")))["pairs"]["AB"]["snps"] is None, (code, out, err))

        # ---- output files that cannot be written
        with open(at("old.json"), "w") as file:
            file.write("old " * 100000)
        code, _, err = run(a, b, "--json", at("old.json"))
        check("an old result file is replaced completely", code == 0 and read(at("old.json")) == read(at("q.json")), err)
        refused("the output is a folder", "it is a folder", a, b, "--json", folder)
        refused("the output folder does not exist", "does not exist", a, b, "--tsv", os.path.join(folder, "no", "x"))
        refused("the output is an input file", "input files", a, b, "--html", b)
        check("... and the input file is still there", read(b).startswith(">chr"))
        refused("one name for two results", "two different results", a, b, "--json", at("same"), "--html", at("same"))
        refused("an option instead of a file name", "must follow", a, b, "--json", "--quiet")
        protected = at("protected.json")
        with open(protected, "w") as file:
            file.write("keep me")
        os.chmod(protected, stat.S_IREAD)
        if hasattr(os, "geteuid") and os.geteuid() == 0:
            print("SKIP  a protected output file (the administrator may write everything)")
        else:
            refused("a protected output file", "cannot be written", a, b, "--json", protected)
            check("... and it still has its old content", read(protected) == "keep me")
        os.chmod(protected, stat.S_IREAD | stat.S_IWRITE)
        if os.path.exists("/dev/full"):
            refused("the disk is full", "the disk is full", a, b, "--html", "/dev/full")
        left = [x for x in os.listdir(folder) if "part" in x]
        check("no half-written file is left", not left, left)

        # ---- names of files
        name = at("Ελλάδα ü 枯草菌 & co.fna")
        write(name, ("chr", first), ("plasmid", second))
        code, _, err = run(name, b, "--html", at("отчёт é.html"), "--json", at("名.json"))
        check("file names with spaces and letters of other languages", code == 0 and os.path.exists(at("отчёт é.html")) and json.loads(read(at("名.json")))["genomes"][0]["file"] == os.path.basename(name), (code, err))
        check("the digest does not depend on names", json.loads(read(at("名.json")))["digest"] == digest)
        if os.name != "nt":                                 # Windows does not allow these letters
            evil = write(at("<img src=x onerror=alert(1)>.fna"), ("<script>alert(2)</script>", first), ("p", second))
            code, _, err = run(evil, b, "--html", at("evil.html"))
            page = read(at("evil.html"))
            check("a file name or a contig name never becomes HTML", code == 0 and "<img src=x" not in page and "<script>alert" not in page, err)
        refused("an input folder instead of a file", os.path.basename(folder), folder, b)

        # ---- two files with the same name: one folder tells which file is which
        def put(path, *contigs):
            os.makedirs(os.path.dirname(at(path)), exist_ok=True)
            return write(at(path), *contigs)
        one, two = put("sample1/out/contigs.fasta", ("chr", first)), put("sample2/out/contigs.fasta", ("chr", b1))
        names = lambda path: [x["file"] for x in json.loads(read(path))["genomes"]]
        code, _, err = run(one, two, "--json", at("n.json"), "--tsv", at("n"), "--vcf", at("n"), "--html", at("n.html"))
        shown = ["sample1/contigs.fasta", "sample2/contigs.fasta"]
        check("the same file name two times: the nearest folder that is different stands in front", code == 0 and names(at("n.json")) == shown, (code, err))
        check("... also in the summary, the VCF file and the report", all(x in read(at(y)) for x in shown for y in ("n.summary.tsv", "n.AB.vcf", "n.html")) and folder not in read(at("n.html")))
        short = put("sample3/out/contigs.fasta", ("chr", "ACGT"))
        refused("... and an error names the right file", "sample3/contigs.fasta: ", one, two, short)
        code, _, err = run(one, put("sample4/out/contigs.fasta", ("x", first), ("x", second)), "--quiet")
        check("... and a warning too", code == 0 and err.startswith("WARNING sample4/contigs.fasta: "), (code, err))
        run(one, one, "--json", at("n.json"))
        check("the same file two times: the plain name", names(at("n.json")) == ["contigs.fasta"] * 2, names(at("n.json")))
        run(one, put("sample1/raw/contigs.fasta", ("chr", b1)), put("sample2/raw/contigs.fasta", ("chr", b1)), "--json", at("n.json"))
        check("one folder is not enough for three files: the plain name", names(at("n.json")) == ["contigs.fasta"] * 3, names(at("n.json")))
        if os.name != "nt":
            run(put("<b onclick=alert(1)>/contigs.fasta", ("chr", first)), put("=1+1\ta\nb/contigs.fasta", ("chr", b1)), "--json", at("n.json"), "--tsv", at("n"), "--html", at("n.html"), "--vcf", at("n"))
            table = [line.split("\t") for line in read(at("n.summary.tsv")).split("\n")]
            check("a folder name with HTML, a tab, a line end and a formula stays text", names(at("n.json")) == ["<b onclick=alert(1)>/contigs.fasta", "=1+1\ta\nb/contigs.fasta"] and "<b onclick" not in read(at("n.html"))
                  and ["genome B", "file", "'=1+1_a_b/contigs.fasta", "text", "The name of the file."] in table and "\n##3GZ_compared_with==1+1_a_b/contigs.fasta\n" in read(at("n.AB.vcf")))

        # ---- the example inside the program
        code, out, err = run("--example", "--threads", "4")
        with open(os.path.join(ROOT, "tests", "expected.json"), encoding="utf-8") as file:
            want = json.load(file)["example"]["digest"]
        check("--example: three pairs, and the expected checksum", code == 0 and [x[:9] for x in out.split("\n")[1:4]] == ["A and B: ", "A and C: ", "B and C: "] and f"digest {want}\n" in out, (code, out, err))
    print("\nAll passed." if not failed else f"\n{failed} FAILED")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
