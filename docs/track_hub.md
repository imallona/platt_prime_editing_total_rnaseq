# UCSC track hub

`make coverage` writes the hub to `results/hub/` and checks it with `hubCheck`. The bigwigs stay in `results/coverage/`, and the `bigDataUrl` entries in `results/hub/hg38/trackDb.txt` point at them as `../../coverage/<library>.<strand>.bw`. The two directories move together or the hub loads empty.

## Layout

`trackDb.txt` sits one level below the hub root, at `hub/hg38/`, so a path relative to it walks up two levels to reach a sibling of `hub/`. The web root is the directory holding both `hub/` and `coverage/`, not `hub/` itself.

`build_track_hub.py` derives that path from `--bigwig-dir` and `--hub-dir` and fails if any entry resolves to nothing on disk. `--bigwig-prefix` overrides it with a literal path or URL, for a deployment serving the bigwigs from somewhere else.

## Local check

```
make serve-hub
```

Serves `results/` on port 8000, `HUB_PORT` to change it. The hub is then at `http://localhost:8000/hub/hub.txt`. genome.ucsc.edu cannot reach that address; this is for a local mirror or for reading the files.

## Deployment

Set both keys under `hub:` in `config/config.yaml`, then:

```
make deploy-hub
```

It copies `hub/` and `coverage/` to `rsync_target` and prints the URL to paste into UCSC, which is `base_url` plus `/hub/hub.txt`.

UCSC fetches the hub from its own servers, so the URL has to resolve from outside ETH. A path on Euler, an address behind the VPN, or one behind basic auth does not work. The repository is private until publication and the hub cannot be, so an unguessable directory name is the available compromise.

## Server settings

The browser reads a bigwig with HTTP range requests, a few kilobytes at a time, rather than downloading it. Four things have to hold.

Range requests have to be answered. Apache does this by default, but `mod_deflate` breaks it: compressing the response changes the length and the range no longer means what the client asked for. Exclude the binary formats.

```
SetEnvIfNoCase Request_URI \.(bw|bb|bam|bai)$ no-gzip dont-vary
```

The certificate has to validate. A self-signed certificate fails inside UCSC with no message beyond an empty hub.

Give UCSC the final URL. A redirect from http to https usually works and is one more thing to rule out when it does not.

`.txt` is served as `text/plain` by default, which is what the hub files need. The bigwigs need no particular type; range support is what matters.

## When it loads empty

UCSC reports a hub it cannot parse, and a hub whose files it cannot read, the same way: no tracks and no error. In order of how often it is the cause: the `bigDataUrl` entries resolve to nothing, the server is not reachable from outside, `mod_deflate` is compressing the bigwigs, or the certificate does not validate.

`hubCheck` catches the first locally. `curl -r 0-99 -o /dev/null -w '%{http_code}\n' <url of one bigwig>` catches the rest; a 206 is what a working server returns, a 200 means the range was ignored.

UCSC caches what it has read. After replacing a bigwig in place, a stale track is the cache, not the file.
