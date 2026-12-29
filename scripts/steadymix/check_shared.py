"""Exercise real TLS, concurrent clients and revisions on a disposable local PostgreSQL.

Supply a trusted PostgreSQL bin directory with initdb, pg_ctl and SSL support.
No external server, original account or user connection string is accessed.
"""

import argparse
import json
import os
import secrets
import socket
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode

ROOT = Path(__file__).resolve().parents[2]


def run(bindir: Path):
    if not __debug__:
        raise RuntimeError("Run without -O")
    os.umask(0o077)
    env = {
        k: v for k, v in os.environ.items() if not k.startswith(("STEADYMIX_", "PG"))
    }
    with tempfile.TemporaryDirectory(prefix="sm-tls-") as d:
        base = Path(d)
        cluster = base / "cluster"
        password = secrets.token_urlsafe(32)
        pw = base / "pw"
        pw.write_text(password + "\n")
        cert, key = base / "local.crt", base / "local.key"

        def call(*args):
            subprocess.run(
                args,
                cwd=base,
                env=env,
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                timeout=45,
            )

        call(
            bindir / "initdb",
            "-A",
            "scram-sha-256",
            "-U",
            "testuser",
            "--pwfile",
            pw,
            "--no-locale",
            "--encoding=UTF8",
            "-D",
            cluster,
            "--no-sync",
        )
        call(
            "openssl",
            "req",
            "-new",
            "-x509",
            "-nodes",
            "-days",
            "1",
            "-subj",
            "/CN=localhost",
            "-addext",
            "subjectAltName=DNS:localhost,IP:127.0.0.1",
            "-newkey",
            "rsa:2048",
            "-out",
            cert,
            "-keyout",
            key,
        )
        with socket.socket() as probe:
            probe.bind(("127.0.0.1", 0))
            port = probe.getsockname()[1]
        (cluster / "pg_hba.conf").write_text(
            "hostssl all all 127.0.0.1/32 scram-sha-256\n"
        )
        with (cluster / "postgresql.conf").open("a") as handle:
            handle.write(
                f"\nlisten_addresses='127.0.0.1'\nport={port}\n"
                f"unix_socket_directories=''\nssl=on\nssl_cert_file='{cert}'\n"
                f"ssl_key_file='{key}'\njit=off\n"
            )
        ctl = bindir / "pg_ctl"
        call(ctl, "-D", cluster, "-l", base / "server.log", "-w", "start")
        try:

            def client(name, *args, payload=None, untrusted=False):
                options = {
                    "sslmode": "verify-full",
                    "sslrootcert": "system" if untrusted else str(cert),
                }
                dsn = (
                    f"postgresql://testuser:{password}@127.0.0.1:{port}/postgres?"
                    + urlencode(options)
                )
                ctx = dict(
                    env,
                    STEADYMIX_DATABASE_URL=dsn,
                    STEADYMIX_REQUIRE_SHARED="1",
                    STEADYMIX_HOME=str(base / name),
                )
                result = subprocess.run(
                    [ROOT / "sm", *args],
                    env=ctx,
                    text=True,
                    capture_output=True,
                    input=json.dumps(payload),
                    timeout=90,
                )
                if password in result.stdout + result.stderr:
                    raise RuntimeError("Unexpected credential disclosure")
                response = json.loads(result.stdout)
                assert result.returncode == (0 if response["ok"] else 2)
                if response["ok"]:
                    assert response["storage"] == "postgresql"
                return response

            cmd = ("preferences", "show")
            assert not client("before", *cmd, untrusted=True)["ok"]
            start = client("one", *cmd)
            assert start["ok"], start.get("error")
            original = start["data"]["revision"]

            def edit(name):
                return client(
                    name,
                    "preferences",
                    "set",
                    "--revision",
                    original,
                    payload={"strategy": name},
                )

            with ThreadPoolExecutor(max_workers=2) as pool:
                results = list(pool.map(edit, ["guard", "steady"]))
            assert sum(r["ok"] for r in results) == 1
            saved = next(r for r in results if r["ok"])["data"]
            assert any(
                "会话" in r.get("error", "") or "版本" in r.get("error", "")
                for r in results
            )
            call(ctl, "-D", cluster, "-l", base / "server.log", "-w", "restart")
            assert client("another", *cmd)["data"] == saved
            assert not (base / "one").exists() and not (base / "another").exists()
            print(
                json.dumps(
                    {
                        "ok": True,
                        "storage": "postgresql",
                        "transport": "TLS verify-full",
                        "untrusted_ca_rejected": True,
                        "simultaneous_writes": 2,
                        "committed": 1,
                        "preserved_after_restart": True,
                    }
                )
            )
        finally:
            call(ctl, "-D", cluster, "-m", "fast", "-w", "stop")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bindir", type=Path)
    run(parser.parse_args().bindir.resolve())
