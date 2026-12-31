#!/usr/bin/env python3
"""Upload a built reference tree's archives to a Zenodo record, and stop before publishing.

  zenodo_upload.py [options] <file> [<file> ...]

  --metadata FILE    JSON with the deposit metadata, as zenodo_metadata.json. Sent only when given
  --deposition ID    add to an existing draft instead of creating one; files already there with a
                     matching checksum are skipped, so an interrupted run can simply be repeated
  --sandbox          sandbox.zenodo.org instead of zenodo.org. Separate account, separate token,
                     test DOIs under the 10.5072 prefix, and the whole environment can be wiped
  --reserve-doi      reserve the DOI now and print it. It does not resolve until the record is
                     published, but it can go into a README or a manuscript before then
  --publish          publish the record. Irreversible: a published record is never deleted, and its
                     files can only be changed for 45 days. Asks for confirmation first
  --user-agent TEXT  the User-Agent to identify this client with (see Rate Limiting in the API docs)
  --dry-run          say what would be done, send nothing
  -h, --help         this message

The token is read from the ZENODO_TOKEN environment variable, never from an argument, so it does not
land in the shell history or in `ps`. It needs the `deposit:write` scope, and `deposit:actions` as
well for --publish. Create one at <base>/account/settings/applications/tokens/new/.

Each upload is checked against the md5 Zenodo reports for it, so a truncated or corrupted transfer is
caught here rather than by whoever downloads it. Uploads go through the files API: 50 GB for the whole
record and for any one file, up to 100 files.

Only the standard library, so it runs wherever the tree was built.
"""

import argparse
import hashlib
import json
import os
import sys
import urllib.error
import urllib.parse
import urllib.request

DEFAULT_UA = "elucidatornf-reference-upload/1.0 (+https://github.com/nickjhathaway/elucidatornf)"


def md5_of(path, chunk=1 << 22):
    h = hashlib.md5()
    with open(path, "rb") as fp:
        for block in iter(lambda: fp.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


class Zenodo:
    def __init__(self, token, sandbox=False, user_agent=DEFAULT_UA, dry_run=False):
        self.base = "https://sandbox.zenodo.org/api" if sandbox else "https://zenodo.org/api"
        self.site = self.base[: -len("/api")]
        self.token = token
        self.user_agent = user_agent
        self.dry_run = dry_run

    def _request(self, method, url, data=None, json_body=None, length=None):
        headers = {"Authorization": f"Bearer {self.token}", "User-Agent": self.user_agent}
        if json_body is not None:
            data = json.dumps(json_body).encode()
            headers["Content-Type"] = "application/json"
        if length is not None:
            # a file object needs an explicit length: urllib will not chunk it
            headers["Content-Length"] = str(length)
            # urllib's default is a form's content type, which the files API refuses
            headers["Content-Type"] = "application/octet-stream"
        req = urllib.request.Request(url, data=data, headers=headers, method=method)
        try:
            with urllib.request.urlopen(req) as r:
                body = r.read()
                return r.status, (json.loads(body) if body else {})
        except urllib.error.HTTPError as e:
            body = e.read()
            try:
                detail = json.loads(body)
            except ValueError:
                detail = {"message": body.decode(errors="replace")}
            raise SystemExit(
                f"{method} {url.split('?')[0]} failed with {e.code}: "
                f"{json.dumps(detail, indent=2)}"
            ) from None

    def create(self):
        if self.dry_run:
            print("would create a new draft deposition")
            return {"id": 0, "links": {"bucket": "DRY-RUN", "html": "DRY-RUN"}, "metadata": {}}
        _, dep = self._request("POST", f"{self.base}/deposit/depositions", json_body={})
        return dep

    def get(self, deposition_id):
        _, dep = self._request("GET", f"{self.base}/deposit/depositions/{deposition_id}")
        return dep

    def put_metadata(self, deposition_id, metadata):
        if self.dry_run:
            print(f"would set metadata on {deposition_id}:\n{json.dumps(metadata, indent=2)}")
            return
        self._request(
            "PUT",
            f"{self.base}/deposit/depositions/{deposition_id}",
            json_body={"metadata": metadata},
        )

    def upload(self, bucket, path):
        name = os.path.basename(path)
        size = os.path.getsize(path)
        if self.dry_run:
            print(f"would upload {name} ({size / 2**30:.2f} GB)")
            return None
        url = f"{bucket}/{urllib.parse.quote(name)}"
        with open(path, "rb") as fp:
            _, res = self._request("PUT", url, data=fp, length=size)
        return res

    def publish(self, deposition_id):
        if self.dry_run:
            print(f"would publish {deposition_id}")
            return {}
        _, res = self._request(
            "POST", f"{self.base}/deposit/depositions/{deposition_id}/actions/publish"
        )
        return res


def main(argv=None):
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument("files", nargs="*")
    ap.add_argument("--metadata")
    ap.add_argument("--deposition", type=int)
    ap.add_argument("--sandbox", action="store_true")
    ap.add_argument("--reserve-doi", action="store_true")
    ap.add_argument("--publish", action="store_true")
    ap.add_argument("--user-agent", default=DEFAULT_UA)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("-h", "--help", action="store_true")
    args = ap.parse_args(argv)
    if args.help:
        print(__doc__)
        return 0

    token = os.environ.get("ZENODO_TOKEN", "")
    if not token and not args.dry_run:
        sys.exit("ZENODO_TOKEN is not set. Create a token with the deposit:write scope and export it.")

    missing = [f for f in args.files if not os.path.isfile(f)]
    if missing:
        sys.exit("not a file: " + ", ".join(missing))
    if len(args.files) > 100:
        sys.exit(f"{len(args.files)} files: a record holds at most 100")
    total = sum(os.path.getsize(f) for f in args.files)
    if total > 50 * 2**30:
        sys.exit(f"{total / 2**30:.1f} GB: a record holds at most 50 GB without a quota increase")

    metadata = None
    if args.metadata:
        with open(args.metadata) as fp:
            metadata = json.load(fp)
        metadata = metadata.get("metadata", metadata)
        # keys beginning with an underscore are notes in the template; Zenodo rejects unknown fields
        metadata = {k: v for k, v in metadata.items() if not k.startswith("_")}
        for field in ("upload_type", "title", "creators", "description", "access_right"):
            if not metadata.get(field):
                sys.exit(f"{args.metadata}: metadata.{field} is required and is empty")
        for who in metadata["creators"]:
            if "CHANGEME" in json.dumps(who):
                sys.exit(f"{args.metadata}: fill in the creators before uploading")
        if metadata.get("access_right") in ("open", "embargoed") and not metadata.get("license"):
            sys.exit(f"{args.metadata}: metadata.license is required for {metadata['access_right']} access")
    if args.reserve_doi:
        metadata = dict(metadata or {}, prereserve_doi=True)

    z = Zenodo(token, sandbox=args.sandbox, user_agent=args.user_agent, dry_run=args.dry_run)
    print(f"site: {z.site}")

    if args.deposition:
        dep = z.get(args.deposition)
        if dep.get("submitted"):
            sys.exit(f"deposition {args.deposition} is already published; its files cannot be replaced here")
    else:
        dep = z.create()
        print(f"draft deposition {dep['id']}: {dep['links'].get('html', '')}")

    if metadata:
        z.put_metadata(dep["id"], metadata)
        if not args.dry_run:
            dep = z.get(dep["id"])
            doi = (dep.get("metadata", {}).get("prereserve_doi") or {}).get("doi")
            if doi:
                print(f"reserved DOI: {doi}  (does not resolve until the record is published)")

    bucket = dep["links"]["bucket"]
    already = {f["filename"]: f.get("checksum", "").removeprefix("md5:") for f in dep.get("files", [])}
    for i, path in enumerate(args.files, 1):
        name = os.path.basename(path)
        local = md5_of(path) if not args.dry_run else ""
        if already.get(name) == local and local:
            print(f"[{i}/{len(args.files)}] {name}: already there and matching, skipped")
            continue
        if name in already:
            sys.exit(f"{name} is already in the deposition with a different checksum; delete it first")
        size = os.path.getsize(path)
        print(f"[{i}/{len(args.files)}] {name}: {size / 2**30:.2f} GB", flush=True)
        res = z.upload(bucket, path)
        if res is None:
            continue
        theirs = res.get("checksum", "").removeprefix("md5:")
        if theirs != local:
            sys.exit(f"{name}: Zenodo stored md5 {theirs}, the file here is {local}. Delete it and retry")
        print(f"    md5 {local} confirmed")

    if args.publish:
        print(
            "\nPublishing is irreversible: the record can never be deleted, and its files can only be\n"
            "changed for 45 days. Metadata stays editable."
        )
        if input(f"Publish deposition {dep['id']} on {z.site}? Type the word publish: ").strip() != "publish":
            print("not published.")
            return 1
        res = z.publish(dep["id"])
        print(f"published: {res.get('doi_url') or res.get('links', {}).get('html', '')}")
    else:
        print(f"\nnot published. Review the draft at {dep['links'].get('html', '')}")
        print("Publish with --deposition %s --publish once the metadata is right." % dep["id"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
