"""Download one openBIS dataset and write a manifest of the files it contains.

Credentials are never taken interactively: Snakemake cannot answer a prompt.
Run openbis_login.py once to save a session token, or export OPENBIS_USER and
OPENBIS_PASSWORD.
"""

import argparse
import os
import sys
import time
from pathlib import Path

import pandas as pd
from pybis import Openbis

MANIFEST_COLUMNS = [
    "dataset_permid",
    "dataset_code",
    "sample_identifier",
    "experiment_identifier",
    "filename",
    "path",
    "size_bytes",
    "crc32",
]


def saved_token(openbis):
    """Token written by openbis_login.py under ~/.pybis, or None.

    Constructing Openbis() does not load it, so it has to be applied explicitly.
    """
    try:
        return openbis._get_saved_token()
    except Exception:
        path = Path.home() / ".pybis" / f"{openbis.hostname}.token"
        return path.read_text().strip() if path.exists() else None


def try_token(openbis, token):
    """True when the token is accepted. An expired token raises rather than
    returning False, and both mean the same thing to the caller."""
    if not token:
        return False
    try:
        openbis.set_token(token)
        return openbis.is_session_active()
    except Exception:
        return False


def connect(url, verify_certificates=True):
    """Return a logged in Openbis session, or exit with instructions.

    `owns_session` records whether this process created the session. A session
    reached through a saved or exported token belongs to whoever logged in, and
    logging it out would invalidate that token for every later run.
    """
    openbis = Openbis(url, verify_certificates=verify_certificates)

    if try_token(openbis, os.environ.get("OPENBIS_TOKEN")):
        openbis.owns_session = False
        return openbis

    stored = saved_token(openbis)
    if try_token(openbis, stored):
        openbis.owns_session = False
        return openbis

    user = os.environ.get("OPENBIS_USER")
    password = os.environ.get("OPENBIS_PASSWORD")
    if user and password:
        openbis.login(user, password, save_token=True)
        openbis.owns_session = True
        return openbis

    if stored:
        sys.exit(
            f"the saved openBIS token for {openbis.hostname} is no longer "
            f"valid. Tokens expire; run 'make openbis-login' again."
        )

    sys.exit(
        "no openBIS session. Run 'make openbis-login' once, or export "
        "OPENBIS_USER and OPENBIS_PASSWORD."
    )


def disconnect(openbis):
    """Log out only when this process created the session.

    Logging out invalidates the token, so a session reached through the token
    saved by openbis_login.py must be left open for the next run.
    """
    if getattr(openbis, "owns_session", False):
        openbis.logout()


def dataset_files(dataset):
    """Return the dataset file table with size and checksum, directories dropped."""
    files = dataset.get_files()
    if not isinstance(files, pd.DataFrame):
        files = pd.DataFrame(files)

    if "isDirectory" in files.columns:
        files = files[~files["isDirectory"].astype(bool)]
    return files.reset_index(drop=True)


def select_by_suffix(paths, suffix):
    return [p for p in paths if str(p).endswith(suffix)]


def resolve_downloaded(destination, path_in_dataset):
    """Find a downloaded file on disk.

    pybis nests files under the dataset permId and an 'original' directory, and
    the exact nesting has changed between versions, so match on the basename
    rather than assuming a layout.
    """
    name = Path(path_in_dataset).name
    matches = sorted(destination.rglob(name))
    return matches[0] if matches else None


def already_complete(destination, files, size_column):
    """True when every expected file is on disk at its expected size."""
    for _, row in files.iterrows():
        found = resolve_downloaded(destination, row["pathInDataSet"])
        if found is None:
            return False
        if size_column and int(row[size_column]) != found.stat().st_size:
            return False
    return True


def download_with_retries(dataset, destination, files, retries, wait_seconds=30):
    for attempt in range(1, retries + 1):
        try:
            dataset.download(
                files=files,
                destination=str(destination),
                create_default_folders=False,
                wait_until_finished=True,
            )
            return
        except Exception as error:
            if attempt == retries:
                raise
            print(f"download failed ({error}), retry {attempt} of {retries - 1}",
                  file=sys.stderr)
            time.sleep(wait_seconds * attempt)


def build_manifest(dataset, files, destination, size_column, checksum_column):
    sample = getattr(dataset, "sample", None)
    experiment = getattr(dataset, "experiment", None)

    rows = []
    for _, row in files.iterrows():
        path_in_dataset = row["pathInDataSet"]
        found = resolve_downloaded(destination, path_in_dataset)
        rows.append({
            "dataset_permid": dataset.permId,
            "dataset_code": dataset.code,
            "sample_identifier": sample.identifier if sample else "",
            "experiment_identifier": experiment.identifier if experiment else "",
            "filename": Path(path_in_dataset).name,
            "path": str(found) if found else "",
            "size_bytes": int(row[size_column]) if size_column else "",
            "crc32": row[checksum_column] if checksum_column else "",
        })
    return pd.DataFrame(rows, columns=MANIFEST_COLUMNS)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--permid", required=True,
                        help="openBIS dataset permId or code")
    parser.add_argument("--destination", required=True,
                        help="directory the files are downloaded into")
    parser.add_argument("--manifest", required=True,
                        help="tsv listing the downloaded files")
    parser.add_argument("--url", default="https://openbis-gfb.ethz.ch")
    parser.add_argument("--suffix", default=".fastq.gz",
                        help="only files with this suffix are downloaded")
    parser.add_argument("--retries", type=int, default=3)
    parser.add_argument("--insecure", action="store_true",
                        help="skip TLS verification; the ETH certificate is "
                             "valid, so this hides problems rather than fixing them")
    args = parser.parse_args()

    destination = Path(args.destination)
    destination.mkdir(parents=True, exist_ok=True)

    openbis = connect(args.url, verify_certificates=not args.insecure)
    try:
        dataset = openbis.get_dataset(args.permid)
        files = dataset_files(dataset)

        wanted = select_by_suffix(files["pathInDataSet"], args.suffix)
        if not wanted:
            sys.exit(f"dataset {args.permid} holds no {args.suffix} file")
        files = files[files["pathInDataSet"].isin(wanted)].reset_index(drop=True)

        size_column = next((c for c in ("fileLength", "fileSize", "size")
                            if c in files.columns), None)
        checksum_column = next((c for c in ("checksumCRC32", "crc32Checksum")
                                if c in files.columns), None)

        if already_complete(destination, files, size_column):
            print(f"{args.permid} already downloaded, skipping transfer")
        else:
            download_with_retries(dataset, destination, wanted, args.retries)

        manifest = build_manifest(dataset, files, destination,
                                  size_column, checksum_column)
        missing = manifest[manifest["path"] == ""]
        if not missing.empty:
            sys.exit("files listed by openBIS are absent after download: "
                     + ", ".join(missing["filename"]))

        Path(args.manifest).parent.mkdir(parents=True, exist_ok=True)
        manifest.to_csv(args.manifest, sep="\t", index=False)
        print(f"wrote {len(manifest)} rows to {args.manifest}")
    finally:
        disconnect(openbis)


if __name__ == "__main__":
    main()
