"""Take files out of a private GitHub repository at a pinned commit.

The two metadata tables live in the umbrella repository, which is private until
publication, so raw.githubusercontent.com returns 404 without credentials.

Two ways in, both pinned to the same commit and chosen by --how rather than by
whichever variables happen to be set, so one command gives one result.

`api` reads the contents API over https and needs a token until the repository
is public. It is the route a cluster job can take: compute nodes reach the
internet through a proxy and ssh to github.com is refused.

`git` fetches the one commit over ssh and reads the blobs out of it without
checking anything out, which needs no credential beyond the key already on the
machine. It asks for the commit itself rather than a branch, so a branch moving
or being merged changes nothing, but it only works where ssh reaches GitHub.

A commit fixes its content, so a hash that does not match means the pin does not
identify what it is supposed to. That fails rather than warning, unlike
check_checksums.py, where an upstream rerun is a normal event.
"""

import argparse
import hashlib
import os
import shutil
import subprocess
import tempfile
import urllib.error
import urllib.request
from pathlib import Path

API = "https://api.github.com/repos/{repo}/contents/{path}?ref={commit}"
TOKEN_VARIABLES = ("GH_TOKEN", "GITHUB_TOKEN")
TIMEOUT = 120


def token():
    """A GitHub token from the environment, or from the gh CLI if it is there.

    The environment comes first: a batch job inherits it through --export=ALL,
    and gh is not installed on every node.
    """
    for name in TOKEN_VARIABLES:
        value = os.environ.get(name)
        if value:
            return value
    try:
        done = subprocess.run(("gh", "auth", "token"), capture_output=True,
                              text=True, check=True, timeout=30)
        return done.stdout.strip()
    except (subprocess.SubprocessError, FileNotFoundError, OSError):
        return ""


def fetch(repo, commit, path, credential):
    """One file's bytes from the contents API."""
    request = urllib.request.Request(
        API.format(repo=repo, commit=commit, path=path),
        headers={"Authorization": f"Bearer {credential}",
                 "Accept": "application/vnd.github.raw",
                 "User-Agent": "platt-prime-editing-total-rnaseq"})
    with urllib.request.urlopen(request, timeout=TIMEOUT) as response:
        return response.read()


def sha256(payload):
    return hashlib.sha256(payload).hexdigest()


def git(*arguments, cwd=None, binary=False):
    return subprocess.run(("git", *arguments), cwd=cwd, capture_output=True,
                          text=not binary, check=True, timeout=600)


def fetch_by_git(url, commit, paths):
    """The same files over ssh, from a one commit fetch that does not survive.

    GitHub serves a bare sha to `git fetch --depth 1`, so the commit is
    requested by name rather than reached through a branch. Nothing is checked
    out: `git cat-file` reads each blob straight out of the object it names.
    """
    directory = tempfile.mkdtemp(prefix="umbrella_")
    try:
        git("init", "--quiet", directory)
        git("remote", "add", "origin", url, cwd=directory)
        git("fetch", "--quiet", "--depth", "1", "origin", commit, cwd=directory)
        return {path: git("cat-file", "blob", f"{commit}:{path}",
                          cwd=directory, binary=True).stdout
                for path in paths}
    except subprocess.CalledProcessError as error:
        detail = error.stderr.strip() if isinstance(error.stderr, str) else ""
        raise SystemExit(
            f"fetching {commit[:8]} from {url} failed: {detail}. This needs an "
            "ssh key that can read the repository, and a commit that is still "
            "reachable there.") from error
    finally:
        shutil.rmtree(directory, ignore_errors=True)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", required=True, help="owner/name")
    parser.add_argument("--commit", required=True, help="full 40 character sha")
    parser.add_argument("--file", action="append", required=True,
                        metavar="PATH=SHA256=OUTPUT",
                        help="repeatable; the path inside the repository, the "
                             "expected sha256, and where to write it")
    parser.add_argument("--how", choices=("git", "api"), default="git",
                        help="git fetches the commit over ssh and needs no "
                             "token; api uses the contents API and needs one "
                             "until the repository is public")
    parser.add_argument("--ssh-url",
                        help="for --how git, git@github.com:owner/name.git")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if len(args.commit) != 40:
        raise SystemExit(
            f"--commit is {args.commit!r}. A branch or a short sha does not pin "
            "the content; give the full 40 character commit.")

    wanted = [item.split("=", 2) for item in args.file]
    if args.how == "git":
        if not args.ssh_url:
            raise SystemExit("--how git needs --ssh-url.")
        payloads = fetch_by_git(args.ssh_url, args.commit,
                                [path for path, _, _ in wanted])
    else:
        credential = token()
        if not credential:
            raise SystemExit(
                "--how api needs a token while the repository is private. Set "
                f"one of {', '.join(TOKEN_VARIABLES)}, or use --how git, "
                "which reads it over ssh instead.")
        payloads = {}
        for path, _, _ in wanted:
            try:
                payloads[path] = fetch(args.repo, args.commit, path, credential)
            except urllib.error.HTTPError as error:
                raise SystemExit(
                    f"{path} at {args.commit[:8]} returned {error.code}. A 404 "
                    "on a private repository is a token without access to it, "
                    "or a commit that does not carry the file.") from error

    for path, expected, output in wanted:
        payload = payloads[path]
        observed = sha256(payload)
        if observed != expected:
            raise SystemExit(
                f"{path} at {args.commit[:8]} hashes to {observed}, not "
                f"{expected}. A commit fixes its content, so the pin and the "
                "recorded hash disagree about which file this is.")

        Path(output).parent.mkdir(parents=True, exist_ok=True)
        Path(output).write_bytes(payload)
        print(f"{len(payload):>9} bytes  {path} -> {output}")


if __name__ == "__main__":
    main()
