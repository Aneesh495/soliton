#!/usr/bin/env python3
"""
Soliton Synthetic Microstructure Feed Generator
Simulates realistic L2/L3 limit order book events and streaming trades over kdb+ v3 IPC.
"""

import argparse
import os
import struct
import socket
import sys
import time
import math
import random
import csv
import uuid
import stat

CSV_FIELDS = (
    "time_nanos", "sym", "price", "size", "side",
    "bestBid", "bestAsk", "midPrice",
)

def pack_ipc_header(payload_len, msg_type=0):
    """
    Format 8-byte kdb+ v3 IPC header:
    endian(1) | msg_type(1) | compressed(0) | unused(0) | total_len(4)
    """
    total_len = payload_len + 8
    return struct.pack("<BBBB I", 1, msg_type, 0, 0, total_len)

def generate_synthetic_data(num_events=5000, initial_price=150.0, output_csv=None, *, seed=None):
    """
    Generate synthetic order flow governed by a 2D Hawkes self/cross-exciting process.
    Dimension 0: Buy order arrivals
    Dimension 1: Sell order arrivals
    """
    if num_events < 0:
        raise ValueError("num_events must be non-negative")
    if not math.isfinite(initial_price) or initial_price <= 0:
        raise ValueError("initial_price must be finite and positive")
    rng = random if seed is None else random.Random(seed)
    print(f"Generating {num_events} high-frequency market events...")
    
    # Hawkes parameters
    mu = [20.0, 20.0]
    alpha = [[8.0, 4.0],
             [4.0, 8.0]]
    beta = [[15.0, 15.0],
            [15.0, 15.0]]
    
    events = []
    t = 0.0
    mid = initial_price
    spread = 0.05
    
    r_state = [[0.0, 0.0], [0.0, 0.0]]
    
    for i in range(num_events):
        # Ogata thinning: between events every nonnegative excitation decays,
        # so the current total intensity dominates the next proposal's rate.
        # A rejected proposal advances time and decays state but is not a jump.
        while True:
            bound = sum(mu[d] + sum(alpha[d][k] * r_state[d][k] for k in range(2)) for d in range(2))
            dt = rng.expovariate(bound)
            t += dt
            for d in range(2):
                for k in range(2):
                    r_state[d][k] *= math.exp(-beta[d][k] * dt)
            lambda0 = mu[0] + alpha[0][0] * r_state[0][0] + alpha[0][1] * r_state[0][1]
            lambda1 = mu[1] + alpha[1][0] * r_state[1][0] + alpha[1][1] * r_state[1][1]
            total_lambda = lambda0 + lambda1
            if rng.random() * bound < total_lambda:
                break

        is_buy = rng.random() < lambda0 / total_lambda
        fired_type = 0 if is_buy else 1
        
        # Increment jump
        for d in range(2):
            r_state[d][fired_type] += 1.0
            
        # Price drift and micro-movement
        price_shock = (0.01 if is_buy else -0.01) * rng.choice([0, 1, 1, 2])
        mid = max(10.0, mid + price_shock)
        
        best_bid = round(mid - 0.5 * spread, 2)
        best_ask = round(mid + 0.5 * spread, 2)
        
        trade_size = rng.choice([100, 200, 300, 500, 1000])
        trade_price = best_ask if is_buy else best_bid
        side_str = "buy" if is_buy else "sell"
        
        events.append({
            "time_nanos": int(t * 1e9),
            "sym": "AAPL",
            "price": trade_price,
            "size": float(trade_size),
            "side": side_str,
            "bestBid": best_bid,
            "bestAsk": best_ask,
            "midPrice": mid
        })
    
    if output_csv:
        destination = os.path.realpath(output_csv)
        directory = os.path.dirname(destination)
        os.makedirs(directory, exist_ok=True)
        # A replacement needs the parent directory and the original file to be writable.
        # Open without truncation to keep permission failures ahead of publication.
        mode = None
        try:
            fd = os.open(destination, os.O_WRONLY | os.O_NONBLOCK)
        except FileNotFoundError:
            pass
        else:
            try:
                info = os.fstat(fd)
                if not stat.S_ISREG(info.st_mode):
                    raise OSError(f"CSV destination is not a regular file: {destination}")
                mode = info.st_mode & 0o777
            finally:
                os.close(fd)
        temporary = os.path.join(directory, f".soliton-feed-{uuid.uuid4().hex}.tmp")
        handle = open(temporary, "x", newline="", encoding="utf-8")
        try:
            with handle as f:
                writer = csv.DictWriter(f, fieldnames=CSV_FIELDS)
                writer.writeheader()
                writer.writerows(events)
                if mode is not None:
                    os.chmod(temporary, mode)
            os.replace(temporary, destination)
        except BaseException:
            try:
                os.unlink(temporary)
            except FileNotFoundError:
                pass
            raise
        print(f"Successfully saved {num_events} records to {output_csv}")
        
    return events

def stream_to_ipc_server(events, host="127.0.0.1", port=5001):
    """
    Connect to Soliton IPC server and stream events over raw TCP socket.
    """
    print(f"Connecting to Soliton IPC server at {host}:{port}...")
    with socket.create_connection((host, port), timeout=5) as s:
        print("Connected! Streaming market events...")
        for ev in events:
            # Build q command expression
            expr = f"trade: trade, enlist `time`sym`price`size`side!({ev['time_nanos']}; `AAPL; {ev['price']}; {ev['size']}; `{ev['side']})"
            payload = expr.encode("utf-8")
            # Wrap as string atom / IPC byte message
            hdr = pack_ipc_header(len(payload) + 1, msg_type=0)
            msg = hdr + b"\x0a" + payload # 10 = char vector
            s.sendall(msg)
    print("Stream completed successfully.")


def main():
    parser = argparse.ArgumentParser(description="Generate synthetic Soliton market events.")
    parser.add_argument("--seed", type=int, help="Replay the same synthetic feed with this seed")
    parser.add_argument("--output", help="CSV destination (default: data/sample_ticks.csv under the project)")
    parser.add_argument("--stream", action="store_true", help="Also send events to the local tickerplant")
    args = parser.parse_args()
    csv_path = args.output or os.path.join(os.path.dirname(__file__), "..", "data", "sample_ticks.csv")
    events = generate_synthetic_data(num_events=5000, output_csv=csv_path, seed=args.seed)
    if args.stream:
        try:
            stream_to_ipc_server(events)
        except OSError as error:
            print(f"Could not stream to 127.0.0.1:5001: {error}. CSV saved to {csv_path}.",
                  file=sys.stderr)
            return 1
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
