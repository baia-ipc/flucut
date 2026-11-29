"""Print the FASTA of the reference of the site, the first base of its
codon and the first base of the site (0-based), for site-codon.

Usage: site_positions.py
"""

import site_lib


def main():
  site = site_lib.priming_site()
  print(site_lib.dataset().get("resources.site_reference"), site.codon,
        site.site)


if __name__ == "__main__":
  main()
