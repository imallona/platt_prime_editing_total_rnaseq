# UCSC track hub

`make coverage` writes the hub to `results/hub/` and checks it with `hubCheck`. The bigwigs stay in `results/coverage/`, and `results/hub/hg38/trackDb.txt` points at them as `../../coverage/<library>.<strand>.bw`.

`trackDb.txt` sits one level below the hub root, so a relative path walks up two levels to reach a sibling of `hub/`. The web root is the directory holding both, not `hub/` itself. `build_track_hub.py` derives the path from `--bigwig-dir` and `--hub-dir` and fails if any entry resolves to nothing; `--bigwig-prefix` overrides it with a literal path or URL.

## Local check

```
make serve-hub
```

Serves `results/` on port 8000, `HUB_PORT` to change it. genome.ucsc.edu cannot reach that address; this is for a local mirror or for reading the files.

## Deployment

Set both keys under `hub:` in `config/config.yaml`, then:

```
make deploy-hub
```

It copies `hub/` and `coverage/` to `rsync_target` and prints `base_url` plus `/hub/hub.txt`, which is what UCSC is given.

UCSC fetches the hub from its own servers, so the URL has to resolve from outside ETH. A path on Euler, an address behind the VPN or one behind basic auth does not work. The repository is private until publication and the hub cannot be, so an unguessable directory name is the available compromise.

## Server settings

The browser reads a bigwig with HTTP range requests rather than downloading it.

Ranges have to be answered. Apache does by default, but `mod_deflate` breaks them: compressing changes the length.

```
SetEnvIfNoCase Request_URI \.(bw|bb|bam|bai)$ no-gzip dont-vary
```

The certificate has to validate; a self-signed one fails inside UCSC with no message. Give UCSC the final URL rather than one that redirects. `.txt` is served as `text/plain` by default, which is what the hub files need.

## When it loads empty

UCSC reports an unparseable hub and an unreadable one the same way: no tracks, no error. In order of likelihood: the `bigDataUrl` resolve to nothing, the server is unreachable from outside, `mod_deflate` is compressing the bigwigs, the certificate does not validate.

`hubCheck` catches the first locally. `curl -r 0-99 -o /dev/null -w '%{http_code}\n' <url of one bigwig>` catches the rest: 206 is a working server, 200 means the range was ignored.

UCSC caches what it has read, so a stale track after replacing a bigwig in place is the cache.
