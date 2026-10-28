"""One page linking the reports that were built, grouped as config/reports.tsv says.

Only the files passed on the command line are linked, so a module that is off
leaves its reports out rather than linking a page that does not exist. A built
report missing from the metadata is listed under Ungrouped, which is how a new
report announces that it needs a row.

A metadata row whose report field is a URL is a page this workflow does not
build. It is linked whatever was passed on the command line and carries no
build time.
"""

import argparse
import datetime
import html
import os.path as op

import pandas as pd

STYLE = """
body { font-family: system-ui, Helvetica, Arial, sans-serif; margin: 2rem auto;
       max-width: 46rem; line-height: 1.5; color: #222; }
h1 { font-size: 1.5rem; margin-bottom: 0.2rem; }
h2 { font-size: 1.05rem; margin-top: 2rem; border-bottom: 1px solid #ddd;
     padding-bottom: 0.2rem; }
ul { list-style: none; padding-left: 0; }
li { margin: 0.7rem 0; }
a { font-weight: 600; text-decoration: none; color: #1a4a7a; }
a:hover { text-decoration: underline; }
.description { display: block; color: #444; font-size: 0.92rem; }
.built { color: #777; font-size: 0.82rem; }
.subtitle { color: #555; }
.released { color: #1b7a3a; font-weight: 600; }
.controlled { color: #1a4a9a; font-weight: 600; }
"""


def is_external(report):
    return report.startswith("http://") or report.startswith("https://")


def built_on(path):
    stamp = datetime.datetime.fromtimestamp(op.getmtime(path))
    return stamp.strftime("%Y-%m-%d %H:%M")


def rows_to_render(metadata, present):
    """Metadata rows for the built reports, then anything built without a row."""
    keep = metadata["report"].isin(present) | metadata["report"].map(is_external)
    known = metadata[keep].copy()
    extra = sorted(set(present) - set(metadata["report"]))
    if extra:
        known = pd.concat([known, pd.DataFrame(
            {"report": extra, "group": "Ungrouped", "title": extra,
             "description": "", "access": "controlled"})], ignore_index=True)
    return known


def render(known, paths, commit):
    by_name = {op.basename(p): p for p in paths}
    out = ["<!DOCTYPE html>", "<html lang='en'>", "<head>",
           "<meta charset='utf-8'>",
           "<meta name='viewport' content='width=device-width, initial-scale=1'>",
           "<title>SF3B1 prime editing, total RNA-seq reports</title>",
           f"<style>{STYLE}</style>", "</head>", "<body>",
           "<h1>SF3B1 prime editing, total RNA-seq</h1>",
           "<p class='subtitle'>HAP1 day 6, stranded total RNA-seq, and the "
           "matched single cell screen.</p>"]
    for group in known["group"].drop_duplicates():
        out.append(f"<h2>{html.escape(group)}</h2>")
        out.append("<ul>")
        for _, row in known[known["group"] == group].iterrows():
            name = row["report"]
            stamp = ("elsewhere, not built here" if is_external(name)
                     else f"built {built_on(by_name[name])}")
            access = "released" if row.get("access") == "released" else "controlled"
            out.append(
                f"<li><a href='{html.escape(name)}'>{html.escape(row['title'])}</a> <span class='{access}'>({access})</span>"
                f"<span class='description'>{html.escape(str(row['description']))}</span>"
                f"<span class='built'>{stamp}</span></li>")
        out.append("</ul>")
    out.append(f"<p class='built'>Index built {commit}.</p>")
    out += ["</body>", "</html>"]
    return "\n".join(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--commit", default="unknown")
    parser.add_argument("reports", nargs="+")
    args = parser.parse_args()

    metadata = pd.read_csv(args.metadata, sep="\t", comment="#")
    present = [op.basename(p) for p in args.reports]
    known = rows_to_render(metadata, present)
    with open(args.output, "w") as handle:
        handle.write(render(known, args.reports, args.commit))
    internal = set(metadata.loc[~metadata["report"].map(is_external), "report"])
    print(f"{len(known)} reports linked, "
          f"{len(internal - set(present))} in the metadata not built")


if __name__ == "__main__":
    main()
