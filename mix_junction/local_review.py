"""Local, user-launched review page. No file browser and no public listener."""

import secrets
import traceback
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

from .plans import preview, refresh


def server(folder, args):
    prefix = "/mix-review/" + secrets.token_urlsafe(24) + "/"
    refresh(folder, getattr(args, "lang", None))

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def respond(self, code, body=b""):
            self.send_response(code)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Cache-Control", "no-store")
            self.send_header("Referrer-Policy", "no-referrer")
            self.send_header("X-Frame-Options", "DENY")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            if self.headers.get("Host") != host or self.path != prefix:
                return self.respond(404)
            self.respond(200, (folder / "report.html").read_bytes())

        def do_POST(self):
            if (
                self.path != prefix + "preview"
                or self.headers.get("Host") != host
                or self.headers.get("Origin") != "http://" + host
                or self.headers.get("X-Review") != "preview"
            ):
                return self.respond(403)
            try:
                preview(folder, args)
            except (
                OSError,
                RuntimeError,
                ValueError,
                ImportError,
                KeyError,
                TypeError,
                IndexError,
            ):
                traceback.print_exc()
                return self.respond(409)
            self.respond(204)

    httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    host = "127.0.0.1:" + str(httpd.server_port)
    return httpd, "http://" + host + prefix


def serve(folder, args):
    httpd, url = server(folder, args)
    print(url, flush=True)
    with httpd:
        httpd.serve_forever()
