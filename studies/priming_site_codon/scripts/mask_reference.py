"""Write the reference of the site with its codon masked (NNN), so that
the aligner favours neither the template codon nor the primer's.

Usage: mask_reference.py > reference_masked.fasta
       mask_reference.py --positions   (prints the codon and the site,
                                        0-based)
"""

import sys

import site_lib


def main():
  site = site_lib.priming_site()
  if sys.argv[1:] == ["--positions"]:
    print(site.codon, site.site)
    return
  seq = site.masked()
  print(f">{site.name}_site_masked")
  for i in range(0, len(seq), 70):
    print(seq[i:i + 70])


if __name__ == "__main__":
  main()
