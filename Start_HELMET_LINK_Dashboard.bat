@echo off
cd /d "%~dp0"
start "HELMET-LINK dashboard" "http://localhost:8765"
py -3 server.py --port COM3
