"""Table 2 and Tables S8 and S9 of the manuscript, from the result tables.

Usage: manuscript_tables.py <study dir> <manuscript dir> <main condition>
Reads the tables of <study dir>/results (summarise.py, the tuning,
versions.py), configs.tsv, conditions.tsv and the scripts run
(trim/<condition>/seed1/<config>.sh), and writes, in <manuscript dir>:
  tab02_trimmers.tex  every configuration on the reads of the main
                      condition: read-level scores and consensus (median
                      and range over the seeds), the codon of the site,
                      time and memory
  tabS08.tex          the command lines of every configuration as run,
                      the parameters chosen by the tuning for each kind
                      of reads, and the versions
  tabS09.tex          every configuration in every condition, and
                      flucut at mean error rates of 1 to 12%
Every number of the tables and of their captions comes from these files.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import configs  # noqa: E402

KIND_NAMES = {"flanks": "random flanks", "barcoded": "barcoded",
              "plain": "no flanks"}
GENOME_NAMES = {"far": "far genome", "near": "near genome"}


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


class Study:
  def __init__(self, path):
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
    self.configs = configs.read_tsv(os.path.join(path, "configs.tsv"))
    self.conditions = configs.read_tsv(os.path.join(path,
                                                    "conditions.tsv"))
    self.kind = {c["condition"]: c["kind"] for c in self.conditions}
    self.genome = {c["condition"]: c["genome"] for c in self.conditions}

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
  rounds = sorted({t["rounds"] for (s, _), t in st.times.items()
                   if s == main})
  timing = (
      "Time is the wall time for %s reads (the reads of seed 1, ten "
      "times), median and range of %s rounds, and memory the peak "
      "resident memory, with %s threads where the tool has an option "
      "for it, on one machine (%s, shared with other users; Text S2)." % (
          num(int(reads["reads_out"]) * 10), words("/".join(rounds)),
          words(st.v("threads")), tex(model(st.v("timings_model"))))
      if rounds else
      "Time and memory are not measured yet.")
  caption = (
      r"Trimming of simulated nanopore reads of a circulating H5N1 virus "
      r"(%s reads per seed, 0--40 random bases at each read end), and the "
      r"IRMA consensus assembled from them: median over five seeds, the "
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
      r"(parameters in Table S8). %s Table S9 gives every configuration "
      r"on the far genome and on barcoded reads and reads without "
      r"flanks.") % (num(reads["reads_out"]), timing)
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
  for genome in ("near", "far"):
    rows.append(r"\multicolumn{%d}{l}{\textit{%s}} \\" % (
        len(kinds) + 1, GENOME_NAMES[genome]))
    for c in st.configs:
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
  with open(out, "w") as f:
    f.write(
        "\\begin{table}[htbp]\n\\caption{(a) Every configuration on both "
        "genomes and the three kinds of reads: template bases removed / "
        "primer-tail, flank and internal-site bases kept (medians over "
        "five seeds; the conserved termini are not counted), and below "
        "them the seeds whose majority consensus carries the template "
        "codon ATA at the internal priming site. The near genome is a "
        "circulating H5N1 virus, 90--98.5\\%% identical to the built-in "
        "references of flucut; the far genome is A/Puerto Rico/8/1934 "
        "with the HA of A/chicken/Cambodia/X0815302/2013, 84--92\\%% "
        "identical. Random flanks: 0--40 random bases at each read end; "
        "barcoded: native barcoding adapters, then the random bases; no "
        "flanks: the reads begin with the primer, as anchored "
        "configurations assume. --: not run on these reads. (b) flucut at "
        "mean error rates of 1 to 12\\%%.}\n"
        "\\label{tab:trimmers-all}\n\\scriptsize\n"
        "\\setlength{\\tabcolsep}{3pt}\n\\begin{tabular}{p{4cm}rrr}\n"
        "\\toprule\nconfiguration & %s \\\\\n\\midrule\n"
        % " & ".join(KIND_NAMES[k] for k in kinds))
    f.write("\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n"
            "\n\\smallskip\n$^a$ given the true genome: an upper bound."
            "\n\n\\bigskip\n(b) flucut on reads of the far genome with "
            "random flanks at five mean error rates (median over five "
            "seeds, the range below it): the error allowance chosen by "
            "\\texttt{-e auto}, or given, the template bases removed, and "
            "the primer-tail, terminus, flank and internal-site bases kept."
            "\n\n\\smallskip\n")
    f.write(
        "\\begin{tabular}{lp{3.4cm}crrrrr}\n\\toprule\nerror & "
        "configuration & allowance & template removed & tails kept & "
        "termini kept & flank kept & site kept \\\\\n\\midrule\n")
    f.write("\n".join(errs) + "\n\\bottomrule\n\\end{tabular}\n"
            "\\end{table}\n")


VERSION_ITEMS = [("flucut", "flucut_version"), ("cutadapt", "cutadapt"),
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
  trim = os.path.join(st.path, "trim")
  rows = []
  for c in st.configs:
    if c["kinds"] == "errors":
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
  versions = "; ".join("%s %s" % (tex(name),
                                  tex(st.v(item).split(",")[0].split()[-1]))
                       for name, item in VERSION_ITEMS)
  with open(out, "w") as f:
    f.write(
        "{\\scriptsize\n\\begin{longtable}{>{\\raggedright}p{2.3cm}"
        ">{\\raggedright}p{3.1cm}>{\\raggedright\\arraybackslash}p{9.1cm}}\n"
        "\\caption{The configurations of the trimming benchmark, as run "
        "(the scripts written by \\texttt{benchmark/trimmers/trimmers.py} "
        "of the flucut repository): the parameters of each tuned "
        "configuration chosen for each kind of reads, and the commands "
        "(on the reads of the near genome with random flanks; "
        "\\texttt{\\$reads} is the input, \\texttt{\\$out} the output "
        "directory, \\texttt{\\$genome} the true genome, "
        "\\texttt{\\$threads} 4). Versions: %s; flucut at commit %s.}"
        "\\label{tab:commands}\\\\\n\\toprule\nconfiguration & parameters "
        "& commands \\\\\n\\midrule\n\\endfirsthead\n\\toprule\n"
        "configuration & parameters & commands \\\\\n\\midrule\n\\endhead\n"
        % (versions, tex(st.v("flucut_commit")[:8])))
    f.write("\n".join(rows) + "\n\\bottomrule\n\\end{longtable}\n"
            "$^a$ given the true genome: an upper bound.\n}\n")


def main():
  if len(sys.argv) != 4:
    sys.exit(__doc__)
  path, out, main_condition = sys.argv[1:]
  st = Study(path)
  table2(st, main_condition, os.path.join(out, "tab02_trimmers.tex"))
  tabS08(st, main_condition, os.path.join(out, "tabS08.tex"))
  tabS09(st, os.path.join(out, "tabS09.tex"))


if __name__ == "__main__":
  main()
