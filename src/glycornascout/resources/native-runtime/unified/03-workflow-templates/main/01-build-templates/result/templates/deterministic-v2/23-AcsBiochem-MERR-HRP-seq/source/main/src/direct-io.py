#!/usr/bin/env python3
# Purpose: Write exact byte streams using aligned direct I/O on congested shared storage
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-27
import mmap
import os
from pathlib import Path

def copy_stream(source, destination, block_size=4*1024*1024):
    destination=Path(destination)
    fd=os.open(destination, os.O_WRONLY|os.O_CREAT|os.O_TRUNC|os.O_DIRECT, 0o644)
    total=0
    buffer=mmap.mmap(-1,block_size)
    try:
        while True:
            payload=source.read(block_size)
            if not payload:
                break
            # BufferedReader.read normally fills the request; pipes can return short blocks.
            while len(payload)<block_size:
                more=source.read(block_size-len(payload))
                if not more:
                    break
                payload+=more
            n=len(payload)
            padded=(n+4095)//4096*4096
            buffer[:n]=payload
            if padded>n:
                buffer[n:padded]=bytes(padded-n)
            written=0
            while written<padded:
                view=memoryview(buffer)[written:padded]
                try:
                    written+=os.write(fd,view)
                finally:
                    view.release()
            total+=n
        os.ftruncate(fd,total)
        os.fsync(fd)
    finally:
        buffer.close()
        os.close(fd)
    return total
