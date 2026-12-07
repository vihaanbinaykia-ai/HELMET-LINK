"""HELMET-LINK external dashboard bridge.

The ESP32 owns acquisition, FFT/coherence, metrics and PSRAM event storage.
This program owns USB serial and serves the browser UI to the laptop or any
phone on the same local network. It uses only Python's standard library and
pyserial, which is already installed on this workstation.
"""

from __future__ import annotations

import argparse
import json
import socket
import threading
import time
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import serial


ROOT = Path(__file__).resolve().parent
PAGE = (ROOT / "index.html").read_bytes()


class HelmetBridge:
    """One-command-at-a-time reader for the ESP32 line protocol."""

    def __init__(self, port: str, baud: int) -> None:
        self._serial = serial.Serial(port, baudrate=baud, timeout=0.2, write_timeout=2)
        self._lock = threading.Lock()

    def request(self, command: str, expected: str = "JSON") -> str:
        with self._lock:
            self._serial.reset_input_buffer()
            self._serial.write((command + "\n").encode("utf-8"))
            self._serial.flush()
            started = False
            kind = ""
            rows: list[str] = []
            # CSV is intentionally large (2,000 raw rows per event). Give it
            # a bounded but generous transfer window so a lost @END never
            # blocks every other dashboard request indefinitely.
            deadline = time.monotonic() + (75 if expected == "CSV" else 12)
            while time.monotonic() < deadline:
                raw = self._serial.readline()
                if not raw:
                    continue
                line = raw.decode("utf-8", errors="replace").rstrip("\r\n")
                if line.startswith("@BEGIN "):
                    started, kind, rows = True, line[7:].strip(), []
                elif started and line == "@END":
                    if kind == "ERROR":
                        try:
                            raise RuntimeError(json.loads("".join(rows)).get("error", "device error"))
                        except json.JSONDecodeError as exc:
                            raise RuntimeError("device sent an invalid error response") from exc
                    if kind != expected:
                        raise RuntimeError(f"expected {expected}, received {kind}")
                    return "\n".join(rows) if kind == "CSV" else "".join(rows)
                elif started and line.startswith("@DATA "):
                    rows.append(line[6:])
                elif started and line.startswith("@ROW "):
                    rows.append(line[5:])
            raise TimeoutError(f"device did not complete {command!r} before the transfer timeout")


def make_handler(bridge: HelmetBridge):
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, fmt: str, *args: object) -> None:
            print(f"{self.address_string()} - {fmt % args}")

        def send_bytes(self, payload: bytes, content_type: str, status: int = 200, filename: str | None = None) -> None:
            self.send_response(status)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(payload)))
            self.send_header("Cache-Control", "no-store")
            if filename:
                self.send_header("Content-Disposition", f'attachment; filename="{filename}"')
            self.end_headers()
            self.wfile.write(payload)

        def json_reply(self, value: str, status: int = 200) -> None:
            self.send_bytes(value.encode("utf-8"), "application/json; charset=utf-8", status)

        def text_reply(self, value: str, status: int = 200) -> None:
            self.send_bytes(value.encode("utf-8"), "text/plain; charset=utf-8", status)

        def do_GET(self) -> None:
            parsed = urlparse(self.path)
            query = parse_qs(parsed.query)
            try:
                if parsed.path in ("/", "/index.html"):
                    self.send_bytes(PAGE, "text/html; charset=utf-8")
                    return
                if parsed.path == "/api/status":
                    self.json_reply(bridge.request("GET STATUS"))
                    return
                if parsed.path == "/api/live":
                    self.json_reply(bridge.request("GET LIVE"))
                    return
                if parsed.path == "/api/events":
                    self.json_reply(bridge.request("GET EVENTS"))
                    return
                if parsed.path == "/api/wave":
                    self.json_reply(bridge.request(f"GET WAVE {query.get('id', [''])[0]}"))
                    return
                if parsed.path == "/api/spec":
                    self.json_reply(bridge.request(f"GET SPEC {query.get('id', [''])[0]}"))
                    return
                if parsed.path == "/api/run":
                    self.text_reply(bridge.request(f"SET RUN {query.get('v', ['0'])[0]}", "TEXT"))
                    return
                if parsed.path == "/api/thr":
                    self.text_reply(bridge.request(f"SET THR {query.get('v', [''])[0]}", "TEXT"))
                    return
                if parsed.path == "/api/tag":
                    event_id = query.get("id", [""])[0]
                    tag = query.get("v", ["untagged"])[0].replace("\n", " ").replace("\r", " ")[:15]
                    self.text_reply(bridge.request(f"SET TAG {event_id} {tag}", "TEXT"))
                    return
                if parsed.path == "/api/baseline":
                    if "clear" in query:
                        command = "SET BASELINE CLEAR"
                    elif "seed" in query:
                        command = "SET BASELINE SEED"
                    elif "manual" in query:
                        try:
                            mean = float(query["manual"][0])
                            sd = float(query.get("sd", [""])[0])
                            n = int(query.get("n", [""])[0])
                        except ValueError:
                            self.text_reply("manual baseline needs numeric mean, sd, and n", 400)
                            return
                        command = f"SET BASELINE MANUAL {mean:.4f} {sd:.4f} {n}"
                    else:
                        self.text_reply("Use a reviewed manual baseline; CURRENT is intentionally disabled.", 400)
                        return
                    self.text_reply(bridge.request(command, "TEXT"))
                    return
                if parsed.path in ("/csv", "/csv/all"):
                    all_events = parsed.path == "/csv/all"
                    command = "GET CSV ALL" if all_events else f"GET CSV {query.get('id', [''])[0]}"
                    csv = bridge.request(command, "CSV") + "\n"
                    name = "helmet_link_session.csv" if all_events else f"helmet_link_event_{query.get('id', ['event'])[0]}.csv"
                    self.send_bytes(csv.encode("utf-8"), "text/csv; charset=utf-8", filename=name)
                    return
                self.text_reply("not found", HTTPStatus.NOT_FOUND)
            except (RuntimeError, TimeoutError, serial.SerialException, ValueError) as exc:
                self.json_reply(json.dumps({"error": str(exc)}), HTTPStatus.SERVICE_UNAVAILABLE)

    return Handler


def local_ip() -> str:
    probe = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    try:
        probe.connect(("192.0.2.1", 80))
        return probe.getsockname()[0]
    except OSError:
        return "127.0.0.1"
    finally:
        probe.close()


def main() -> None:
    parser = argparse.ArgumentParser(description="Serve the HELMET-LINK external dashboard.")
    parser.add_argument("--port", default="COM3", help="ESP32 USB serial port, default COM3")
    parser.add_argument("--baud", type=int, default=921600, help="serial baud rate, default 921600")
    parser.add_argument("--http-port", type=int, default=8765, help="dashboard HTTP port, default 8765")
    args = parser.parse_args()
    bridge = HelmetBridge(args.port, args.baud)
    httpd = ThreadingHTTPServer(("0.0.0.0", args.http_port), make_handler(bridge))
    print(f"HELMET-LINK dashboard: http://localhost:{args.http_port}")
    print(f"Phone on the same Wi-Fi: http://{local_ip()}:{args.http_port}")
    print("Keep the ESP32 connected to this laptop by USB. Press Ctrl+C to stop.")
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        httpd.server_close()
        bridge._serial.close()


if __name__ == "__main__":
    main()
