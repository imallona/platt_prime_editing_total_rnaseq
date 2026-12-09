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
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo", required=True)
    parser.add_argument("--commit", required=True)
    parser.add_argument("--file", action="append", required=True)
    parser.add_argument("--how", choices=("git", "api"), default="git")
    parser.add_argument("--ssh-url")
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
