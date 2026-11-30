"""The tables of the comparison for the manuscript, in LaTeX.

Usage: manuscript_tables.py <output dir> <configs.tsv> <samples.tsv>
    <genomes.tsv> <settings.yaml> <tables dir>
Reads the tables of <output dir>/results (summarise.py, the tuning,
versions.py, genome_identity.tsv) and the scripts run
(work/trim/<set>/seed1/<config>.sh), the configurations, the sets of
reads and the genomes of the dataset (genomes.tsv: label, caption) and
the settings (main_set, error_set, timings.copies, and the words naming
the other tables: manuscript.*), and writes, in <tables dir>:
  trimmers.tex          every configuration on the reads of the main
                        set: read-level scores and consensus (median and
                        range over the seeds), the codon of the site,
                        time and memory
  trimmer_commands.tex  the command lines of every configuration as run,
                        the parameters chosen by the tuning for each
                        kind of reads, and the versions
  trimmers_all.tex      every configuration on every set, and flucut on
                        the error series
Every number of the tables and of their captions comes from these files.
"""

import os
import subprocess
import sys

import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import configs  # noqa: E402

# the kinds of reads of the benchmark (read-simulation simulate: flanks are its
# default, 0-40 random bases at each read end; barcoded: --barcodes;
# plain: --flank-max 0)
KIND_NAMES = {"flanks": "random flanks", "barcoded": "barcoded",
              "plain": "no flanks"}
KIND_READS = {"flanks": "reads with random flanks",
              "barcoded": "barcoded reads", "plain": "reads without flanks"}
KIND_CAPTIONS = {
    "flanks": "0--40 random bases at each read end",
    "barcoded": "native barcoding adapters, then the random bases",
    "plain": "the reads begin with the primer, as anchored "
             "configurations assume"}


def tex(text):
  """Text escaped for LaTeX."""
  out = []
  for ch in text:
    out.append({"\\": r"\textbackslash{}", "$": r"\$", "_": r"\_",
                "^": r"\^{}", "{": r"\{", "}": r"\}", "%": r"\%",
                "&": r"\&", "#": r"\#", "~": r"\~{}"}.get(ch, ch))
  return "".join(out).replace("--", "-{}-")


def num(x):
  """1,234 for a count; one or two decimals for a fraction."""
  if x in ("NA", None, ""):
    return "--"
  v = float(x)
  if v == int(v):
    return "{:,}".format(int(v))
  return ("%.2f" % v) if v < 10 else ("{:,.1f}".format(v))


def span(row, measure):
  lo, hi = row[measure + "_min"], row[measure + "_max"]
  return "" if lo == hi else "%s--%s" % (num(lo), num(hi))


def cell(row, measure):
  """median (min--max), or the value alone when the three are equal."""
  s = span(row, measure)
  return num(row[measure]) + (" (%s)" % s if s else "")


def breakable(text):
  """LaTeX text which may break after a slash or a written newline."""
  return text.replace("/", r"/\allowbreak{}").replace(
      r"\textbackslash{}n", r"\textbackslash{}n\allowbreak{}")


def words(n):
  """A small number in words."""
  return {"1": "one", "2": "two", "3": "three", "4": "four", "5": "five",
          "6": "six", "8": "eight", "10": "ten"}.get(n, n)


def model(text):
  """A processor model without trademarks and clock: Intel Xeon Gold 6154."""
  text = text.replace("(R)", "").replace("(TM)", "")
  return " ".join(text.split(" CPU")[0].split())


def index(path, keys):
  if not os.path.exists(path):
    return {}
  return {tuple(r[k] for k in keys): r for r in configs.read_tsv(path)}


def label(config):
  return tex(config["label"]) + ("$^{a}$" if config["upper"] == "1" else "")


def codon_cell(row):
  """seeds with the template codon ATA, of all seeds"""
  if row is None:
    return "--"
  counts = dict(item.rsplit("×", 1) for item in row["codon"].split(","))
  return "%s/%s" % (counts.get("ATA", "0"), row["seeds"])


def two_line_rows(name, cols):
  """A row of medians and, under it, a row of ranges in small type."""
  lines = [name + " & " + " & ".join(m for m, _ in cols) + r" \\"]
  if any(s for _, s in cols):
    lines.append(" & " + " & ".join(r"{\tiny %s}" % s if s else ""
                                    for _, s in cols) + r" \\[2pt]")
  return lines


def percent(x):
  """89.6 for 0.896; 92 for 0.92"""
  return ("%.1f" % (100 * x)).replace(".0", "")


def joined(items):
  """a, b and c"""
  return items[0] if len(items) == 1 else \
      ", ".join(items[:-1]) + " and " + items[-1]


class Study:
  def __init__(self, path, configs_path, samples, genomes, settings):
    self.path = path
    r = os.path.join(path, "results")
    self.reads = index(os.path.join(r, "reads_summary.tsv"),
                       ("condition", "config"))
    self.cons = index(os.path.join(r, "consensus_summary.tsv"),
                      ("condition", "config", "consensus"))
    self.times = index(os.path.join(r, "timings_summary.tsv"),
                       ("set", "config"))
    self.errors = index(os.path.join(r, "error_summary.tsv"),
                        ("error_rate", "config"))
    self.versions = {r["item"]: r["value"] for r in configs.read_tsv(
        os.path.join(r, "versions.tsv"))} if os.path.exists(
            os.path.join(r, "versions.tsv")) else {}
    self.chosen = configs.read_tsv(os.path.join(r, "tuning",
                                                "chosen.tsv"))
    self.configs = configs.read_tsv(configs_path)
    self.conditions = configs.read_tsv(samples)
    self.kind = {c["sample"]: c["kind"] for c in self.conditions}
    self.genome = {c["sample"]: c["genome"] for c in self.conditions}
    self.genomes = configs.read_tsv(genomes)
    with open(settings) as f:
      self.settings = yaml.safe_load(f)
    self.identity = {}
    for row in configs.read_tsv(os.path.join(r, "genome_identity.tsv")):
      self.identity.setdefault(row["genome"], []).append(
          float(row["identity"]))

  def ref(self, name):
    """the words naming another table or text of the manuscript"""
    return self.settings["manuscript"][name]

  def caption(self, genome):
    return next(g["caption"] for g in self.genomes if g["label"] == genome)

  def identities(self, genome):
    values = self.identity[genome]
    return "%s--%s\\%%" % (percent(min(values)), percent(max(values)))

  def set_words(self, name):
    """the near genome with random flanks"""
    return "the %s genome with %s" % (self.genome[name],
                                      KIND_NAMES[self.kind[name]])

  def v(self, item):
    return self.versions.get(item, "NA")


def table2(st, main, out):
  rows = []
  for c in st.configs:
    r = st.reads.get((main, c["name"]))
    if r is None or not configs.runs_on(c, st.kind[main]):
      continue
    a = st.cons.get((main, c["name"], "amended"))
    p = st.cons.get((main, c["name"], "majority"))
    t = st.times.get((main, c["name"]))
    cols = [(num(r[m]), span(r, m)) for m in
            ("template_out", "tail_kept", "terminus_kept", "flank_kept",
             "internal_kept")]
    cols += [(num(a[m]), span(a, m)) if a else ("--", "")
             for m in ("missing", "errors")]
    cols.append((codon_cell(p), ""))
    if t and t["wall_s"] != "NA":
      cols += [(num(t["wall_s"]), span(t, "wall_s")), (num(t["peak_mb"]), "")]
    else:
      cols += [("--", ""), ("--", "")]
    rows += two_line_rows(label(c), cols)
  reads = st.reads[(main, "untrimmed")]
  copies = str(st.settings["timings"]["copies"])
  rounds = sorted({t["rounds"] for (s, _), t in st.times.items()
                   if s == main})
  timing = (
      "Time is the wall time for %s reads (the reads of seed 1, %s "
      "times), median and range of %s rounds, and memory the peak "
      "resident memory, with %s threads where the tool has an option "
      "for it, on one machine (%s; %s)." % (
          num(int(reads["reads_out"]) * int(copies)), words(copies),
          words("/".join(rounds)), words(st.v("threads")),
          tex(model(st.v("timings_model"))), st.ref("machine_text"))
      if rounds else
      "Time and memory are not measured yet.")
  others = [g["label"] for g in st.genomes if g["label"] != st.genome[main]]
  other_kinds = [KIND_READS[k] for k in KIND_NAMES if k != st.kind[main]]
  caption = (
      r"Trimming of simulated nanopore reads of %s "
      r"(%s reads per seed, %s), and the "
      r"IRMA consensus assembled from them: median over %s seeds, the "
      r"range below it. Template removed includes the template of reads "
      r"a tool did not write; termini kept are primer bases that are the "
      r"segment's own conserved terminus, which flucut keeps on purpose "
      r"at read ends it classifies as terminal. Consensus: the amended "
      r"consensus with the reference elongation, summed over the eight "
      r"segments; missing at ends counts the segment-end bases absent (25 "
      r"per segment lie under the primers), errors the bases beyond the "
      r"ends and the differences inside. Codon: seeds whose majority "
      r"consensus carries the template codon ATA at the internal priming "
      r"site. The comparators were tuned on reads of another seed "
      r"(parameters in %s). %s %s gives every configuration "
      r"on %s and on %s.") % (
          st.caption(st.genome[main]), num(reads["reads_out"]),
          KIND_CAPTIONS[st.kind[main]], words(reads["seeds"]),
          st.ref("commands_table"), timing, st.ref("all_table"),
          joined(["the %s genome" % g for g in others]),
          joined(other_kinds))
  with open(out, "w") as f:
    f.write("\\begin{table}[htbp]\n\\caption{%s}\n" % caption)
    f.write("\\label{tab:trimmers}\n\\scriptsize\n"
            "\\setlength{\\tabcolsep}{2.5pt}\n"
            "\\begin{tabular}{p{2.5cm}rrrrrrrcrr}\n\\toprule\n")
    f.write(" & \\multicolumn{5}{c}{bases, read level} & "
            "\\multicolumn{3}{c}{IRMA consensus} & & \\\\\n"
            "\\cmidrule(lr){2-6}\\cmidrule(lr){7-9}\n"
            "configuration & template & primer tails & termini & flank & "
            "site & missing & errors & codon & time & memory \\\\\n"
            " & removed & kept & kept & kept & kept & at ends & & ATA & "
            "(s) & (MB) \\\\\n\\midrule\n")
    f.write("\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n\n"
            "\\smallskip\n\\footnotesize\n$^a$ given the true genome "
            "(references of flucut; the mapping before iVar and samtools "
            "ampliconclip), which a real sample never has: an upper "
            "bound.\n\\end{table}\n")


def tabS09(st, out):
  kinds = list(KIND_NAMES)
  cond_of = {(st.genome[c], st.kind[c]): c for c in st.kind}
  rows = []
  for genome in [g["label"] for g in st.genomes]:
    rows.append(r"\multicolumn{%d}{l}{\textit{%s genome}} \\" % (
        len(kinds) + 1, genome))
    for c in st.configs:
      if c["kinds"] == "extra":
        continue
      cols = []
      for kind in kinds:
        cond = cond_of.get((genome, kind))
        r = st.reads.get((cond, c["name"]))
        p = st.cons.get((cond, c["name"], "majority"))
        if r is None or not configs.runs_on(c, kind):
          cols.append(("--", ""))
          continue
        kept = sum(int(r[m]) for m in ("tail_kept", "flank_kept",
                                        "internal_kept"))
        cols.append(("%s / %s" % (num(r["template_out"]), num(kept)),
                     "ATA %s" % codon_cell(p)))
      rows += two_line_rows(label(c), cols)
  errs = []
  for (rate, config), r in sorted(st.errors.items(), key=lambda kv: (
      float(kv[0][0]), [c["name"] for c in st.configs].index(kv[0][1]))):
    name = next(c for c in st.configs if c["name"] == config)
    allowance = ",".join(sorted({x.rsplit("×", 1)[0]
                                 for x in r["max_errors"].split(",")}))
    cols = [(allowance, "")] + [(num(r[m]), span(r, m)) for m in (
        "template_out", "tail_kept", "terminus_kept", "flank_kept",
        "internal_kept")]
    errs += two_line_rows("%s\\%% & %s" % (num(float(rate) * 100),
                                            label(name)), cols)
  seeds = words(next(iter(st.reads.values()))["seeds"])
  genomes = []
  for i, g in enumerate(st.genomes):
    genomes.append("the %s genome is %s, %s identical%s" % (
        g["label"], g["caption"], st.identities(g["label"]),
        " to the built-in references of flucut" if i == 0 else ""))
  genomes = "; ".join(genomes)
  rates = sorted({float(rate) for rate, _ in st.errors})
  error_set = st.settings["error_set"]
  kinds_text = "; ".join("%s: %s" % (KIND_NAMES[k], KIND_CAPTIONS[k])
                         for k in kinds)
  head_a = ("\\toprule\nconfiguration & %s \\\\\n\\midrule\n"
            % " & ".join(KIND_NAMES[k] for k in kinds))
  head_b = ("\\toprule\nerror & configuration & allowance & template "
            "removed & tails kept & termini kept & flank kept & site kept "
            "\\\\\n\\midrule\n")
  with open(out, "w") as f:
    f.write(
        "{\\scriptsize\n\\setlength{\\tabcolsep}{3pt}\n"
        "\\begin{longtable}{>{\\raggedright\\arraybackslash}p{4cm}rrr}\n"
        "\\caption{(a) Every configuration on %s "
        "genomes and the %s kinds of reads: template bases removed / "
        "primer-tail, flank and internal-site bases kept (medians over "
        "%s seeds; the conserved termini are not counted), and below "
        "them the seeds whose majority consensus carries the template "
        "codon ATA at the internal priming site. %s. %s. --: not run on "
        "these reads. (b) flucut at mean error rates of %s to %s\\%%.}"
        "\\label{tab:trimmers-all}\\\\\n"
        % ("both" if len(st.genomes) == 2 else words(str(len(st.genomes))),
           words(str(len(kinds))), seeds, genomes[0].upper() + genomes[1:],
           kinds_text[0].upper() + kinds_text[1:],
           percent(rates[0]), percent(rates[-1])))
    f.write(head_a + "\\endfirsthead\n" + head_a + "\\endhead\n")
    f.write("\n".join(rows) + "\n\\bottomrule\n\\end{longtable}\n"
            "$^a$ given the true genome: an upper bound.\n\n"
            "\\begin{longtable}{l>{\\raggedright\\arraybackslash}"
            "p{3.4cm}crrrrr}\n"
            "\\caption*{(b) flucut on reads of %s at %s mean error "
            "rates (median over %s seeds, the range below it): the error "
            "allowance chosen by "
            "\\texttt{-e auto}, or given, the template bases removed, and "
            "the primer-tail, terminus, flank and internal-site bases kept."
            "}\\\\\n" % (st.set_words(error_set),
                         words(str(len(rates))), seeds))
    f.write(head_b + "\\endfirsthead\n" + head_b + "\\endhead\n")
    f.write("\n".join(errs) + "\n\\bottomrule\n\\end{longtable}\n}\n")


def tag_commit(tag):
  """the commit of a tag of the repository holding this script, or ''"""
  r = subprocess.run(
      ["git", "-C", os.path.dirname(os.path.abspath(__file__)), "rev-parse",
       "--verify", "-q", tag + "^{commit}"],
      capture_output=True, text=True)
  return r.stdout.strip() if r.returncode == 0 else ""


def flucut_release(st):
  """flucut 0.1 (commit 840f5a76): the version flucut gave and its commit,
  as recorded, or, when the run recorded only the checksum of the binary,
  the commit of the release tag v<version>"""
  version = st.v("flucut_version").split()[-1]
  commit = st.v("flucut_commit")
  if commit.startswith("sha256:"):
    commit = tag_commit("v" + version) or commit
  if commit.startswith("sha256:"):
    return "flucut %s (binary sha256 %s)" % (version, commit[7:19])
  return "flucut %s (commit %s)" % (version, commit[:8])


VERSION_ITEMS = [("cutadapt", "cutadapt"),
                 ("BBTools", "bbduk"), ("IRMA-core", "irma_core"),
                 ("Porechop_ABI", "porechop_abi"), ("dorado", "dorado"),
                 ("fastp", "fastp"), ("fastplong", "fastplong"),
                 ("iVar", "ivar"), ("samtools", "samtools"),
                 ("minimap2", "minimap2"), ("Barbell", "barbell"),
                 ("IRMA", "irma")]


def tabS08(st, main, out):
  chosen = {}
  for r in st.chosen:
    chosen.setdefault(r["config"], []).append(
        "%s: %s" % (KIND_NAMES.get(r["kind"], r["kind"]), r["params"]))
  trim = os.path.join(st.path, "work", "trim")
  rows = []
  for c in st.configs:
    if c["kinds"] == "extra":
      continue
    cond = main if configs.runs_on(c, st.kind[main]) else next(
        d for d in sorted(os.listdir(trim)) if configs.runs_on(c, st.kind[d]))
    with open(os.path.join(trim, cond, "seed1", c["name"] + ".sh")) as f:
      body = f.read().split("# command\n", 1)[1]
    command = r"\newline ".join(breakable(tex(l))
                                 for l in body.rstrip().split("\n"))
    params = r"\newline ".join(tex(p) for p in sorted(
        chosen.get(c["name"], []))) or tex(c["params"]) or "defaults"
    rows.append(r"%s & %s & \texttt{%s} \\" % (label(c), params, command))
  versions = "; ".join([tex(flucut_release(st))] + [
      "%s %s" % (tex(name), tex(st.v(item).split(",")[0].split()[-1]))
      for name, item in VERSION_ITEMS])
  with open(out, "w") as f:
    f.write(
        "{\\scriptsize\n\\begin{longtable}{>{\\raggedright}p{2.3cm}"
        ">{\\raggedright}p{3.1cm}>{\\raggedright\\arraybackslash}p{9.1cm}}\n"
        "\\caption{The configurations of the trimming benchmark, as run "
        "(the scripts written by \\texttt{benchmark/trimmers/trimmers.py} "
        "of the flucut repository): the parameters of each tuned "
        "configuration chosen for each kind of reads, and the commands "
        "(on the reads of %s; "
        "\\texttt{\\$reads} is the input, \\texttt{\\$out} the output "
        "directory, \\texttt{\\$genome} the true genome, "
        "\\texttt{\\$threads} %s). Versions: %s.}"
        "\\label{tab:commands}\\\\\n\\toprule\nconfiguration & parameters "
        "& commands \\\\\n\\midrule\n\\endfirsthead\n\\toprule\n"
        "configuration & parameters & commands \\\\\n\\midrule\n\\endhead\n"
        % (st.set_words(main), st.v("threads"), versions))
    f.write("\n".join(rows) + "\n\\bottomrule\n\\end{longtable}\n"
            "$^a$ given the true genome: an upper bound.\n}\n")


def main():
  if len(sys.argv) != 7:
    sys.exit(__doc__)
  path, configs_path, samples, genomes, settings, out = sys.argv[1:]
  st = Study(path, configs_path, samples, genomes, settings)
  main_set = st.settings["main_set"]
  table2(st, main_set, os.path.join(out, "trimmers.tex"))
  tabS08(st, main_set, os.path.join(out, "trimmer_commands.tex"))
  tabS09(st, os.path.join(out, "trimmers_all.tex"))


if __name__ == "__main__":
  main()
