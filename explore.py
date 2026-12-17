"""Run the interactive Mondrian solver locally on Python 3.10+."""

import argparse
import json
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlsplit

from search import Limits, search

ROOT = Path(__file__).resolve().parent
ASSETS = {
    "/": ("viewer.html", "text/html"),
    "/examples/run.json": ("examples/run.json", "application/json"),
    "/examples/solution.csv": ("examples/solution.csv", "text/csv"),
}
SOLVING = threading.Lock()


class Handler(BaseHTTPRequestHandler):
    def respond(self, status, data, mime="application/json"):
        self.send_response(status)
        self.send_header("Content-Type", mime + "; charset=utf-8")
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self):
        item = ASSETS.get(urlsplit(self.path).path)
        if item is None:
            self.send_error(404)
            return
        name, mime = item
        self.respond(200, (ROOT / name).read_bytes(), mime)

    def do_POST(self):
        if self.path != "/solve":
            self.send_error(404)
            return
        try:
            size = int(self.headers.get("Content-Length", 0))
            if (
                not 0 < size <= 128
                or self.headers.get("X-Mondrian-Run") != "1"
                or self.headers.get_content_type() != "application/json"
            ):
                raise ValueError
            req = json.loads(self.rfile.read(size))
            first, last, degree = req["first"], req["last"], req["degree"]
            if not all(type(n) is int for n in (first, last, degree)):
                raise ValueError
            if not (2 <= first <= last <= 24 and degree in (3, 4)):
                raise ValueError
        except (ValueError, KeyError, TypeError, RecursionError):
            self.respond(
                400,
                b'{"error":"Choose counts between 2 and 24 and a degree of 3 or 4."}',
            )
            return

        if not SOLVING.acquire(blocking=False):
            self.respond(
                409, b'{"error":"A search is already running. Try again shortly."}'
            )
            return
        try:
            start = time.perf_counter()
            rows, result = search(first, last, Limits(degree=degree), audit=True)
            report = {
                "records": rows,
                "result": result,
                "seconds": time.perf_counter() - start,
            }
        except (ArithmeticError, RuntimeError, ValueError):
            import traceback

            traceback.print_exc()
            self.respond(
                500, b'{"error":"The solver stopped before completing the search."}'
            )
            return
        finally:
            SOLVING.release()
        self.respond(200, json.dumps(report).encode())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bind", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=3000)
    args = parser.parse_args()
    with ThreadingHTTPServer((args.bind, args.port), Handler) as server:
        print(f"Serving on http://{args.bind}:{args.port}", flush=True)
        server.serve_forever()
