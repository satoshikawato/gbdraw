"""The Playwright test server holds a burst of connections in its listen queue.

A routed page fetches every request from the test process on a connection of its
own, so a page reload opens some 350 connections at once. A server whose listen
queue cannot hold them makes Linux drop the rest, and their retries back off to
a minute and more (OV-4508).
"""

from __future__ import annotations

import importlib.util
import socket
import sys
from http.server import SimpleHTTPRequestHandler
from pathlib import Path

import pytest

SERVER_PATH = Path(__file__).resolve().parents[1] / "tools" / "serve_web_tests.py"
BURST = 400


def _load_server_module():
    spec = importlib.util.spec_from_file_location("serve_web_tests", SERVER_PATH)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.skipif(sys.platform != "linux", reason="Linux drops a connection its listen queue cannot hold")
def test_listen_queue_holds_a_reload_burst() -> None:
    server = _load_server_module().make_server(0, SimpleHTTPRequestHandler)
    clients: list[socket.socket] = []
    try:
        port = server.server_address[1]
        # Nothing accepts while the clients connect, so each connection the
        # queue cannot hold stays unanswered and its connect times out.
        for index in range(BURST):
            client = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
            clients.append(client)
            client.settimeout(0.5)
            try:
                client.connect(("127.0.0.1", port))
            except TimeoutError:
                pytest.fail(f"connection {index + 1} of {BURST} was not queued")
    finally:
        for client in clients:
            client.close()
        server.server_close()


def test_main_serves_through_make_server(monkeypatch: pytest.MonkeyPatch) -> None:
    """playwright.config.js starts the server through main(), so main() must build it with make_server."""
    module = _load_server_module()
    ports: list[int] = []
    served: list[int] = []

    class RecordedServer:
        def serve_forever(self) -> None:
            served.append(ports[-1])

    def make_server(port: int, handler: object) -> RecordedServer:
        ports.append(port)
        return RecordedServer()

    def direct_server(*args: object, **kwargs: object) -> None:
        pytest.fail("main() built a server without make_server")

    monkeypatch.setattr(module, "make_server", make_server)
    monkeypatch.setattr(module, "ThreadingHTTPServer", direct_server)
    monkeypatch.setattr(sys, "argv", ["serve_web_tests.py", "--port", "0"])
    module.main()
    assert ports == [0]
    assert served == [0]
