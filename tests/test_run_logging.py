"""Verify full archives, live-stage collapse in a PTY, and error capture."""
import errno
import fcntl
import os
from pathlib import Path
import pty
import select
import signal
import struct
import subprocess
import sys
import tempfile
import termios
import time

binary=str(Path(sys.argv[1]).resolve())
root=Path(__file__).resolve().parents[1]
source=root/'scripts/aligned_sequences/segment_10.aligned.fasta'

def terminal_run(command, expected=0, interrupt=False):
    master,slave=pty.openpty()
    fcntl.ioctl(slave,termios.TIOCSWINSZ,struct.pack('HHHH',36,120,0,0))
    process=subprocess.Popen(command,stdin=slave,stdout=slave,stderr=slave,cwd=root,
                             env={**os.environ,'TERM':'xterm-256color'})
    os.close(slave)
    chunks=[]
    interrupted=False
    deadline=time.monotonic()+90
    try:
        while True:
            assert time.monotonic()<deadline,'live terminal run stalled'
            ready,_,_=select.select([master],[],[],.2)
            if ready:
                try: chunk=os.read(master,65536)
                except OSError as error:
                    if error.errno==errno.EIO: break
                    raise
                if not chunk: break
                chunks.append(chunk)
                if interrupt and not interrupted and b'\x1b[?1049h' in b''.join(chunks):
                    process.send_signal(signal.SIGINT)
                    interrupted=True
            elif process.poll() is not None:
                break
        assert process.wait(timeout=5)==expected
    finally:
        if process.poll() is None: process.kill();process.wait()
        os.close(master)
    return b''.join(chunks).decode(errors='replace')

with tempfile.TemporaryDirectory(prefix='dpro log ') as tmp:
    tmp=Path(tmp)
    def command(prefix,extra=()):
        return [binary,'-i',str(source),'-o',str(prefix),'--dimer-iterations','5','--dimer-restarts','2',
                '--dimer-objectives','min-affected-primers',*extra]
    # Redirected output remains readable and its complete archive includes startup.
    plain=tmp/'plain'
    result=subprocess.run(command(plain),cwd=root,text=True,capture_output=True)
    assert result.returncode==0,result.stderr
    archive=Path(str(plain)+'.log').read_text()
    assert '\x1b' not in archive and '\x1b' not in result.stdout
    for token in ('Command executed:','Program Parameters','Running: PDR',
                  'Candidate pairs after MSA filtering','SA Search','Final panel reports',
                  'Full run log:'):
        assert token in archive,token
    # Live output really removes old details from new frames; file retains them.
    live=tmp/'live'
    output=terminal_run(command(live))
    assert '\x1b[?1049h' in output and '\x1b[?1049l' in output
    frames=output.split('\x1b[H\x1b[2J')
    selection_frames=[frame for frame in frames if 'Running: [2/5] PrimerSelection' in frame]
    assert selection_frames
    for frame in selection_frames:
        assert 'Search completed!' not in frame
        assert '[done] [1/5] PDR' in frame
    final=output.rsplit('\x1b[?1049l',1)[1]
    assert '[done] [1/5] PDR' in final and '[done] [4/5] DimerMinimization' in final
    assert '[done] [5/5] AffectedRegionExpansion' in final
    assert 'SA Search' not in final and 'Candidate pairs after MSA filtering' not in final
    live_archive=Path(str(live)+'.log').read_text()
    assert '\x1b' not in live_archive and 'Search completed!' in live_archive
    assert 'SA Search' in live_archive and 'Candidate pairs after MSA filtering' in live_archive
    assert Path(str(live)+'.bed').read_bytes()==Path(str(plain)+'.bed').read_bytes()
    # Explicit plain mode works even when connected to a terminal.
    terminal_plain=terminal_run(command(tmp/'terminal-plain',['--console-mode','plain']))
    assert '\x1b' not in terminal_plain and 'SA Search' in terminal_plain
    # Errors from stderr go into a custom log, including pre-open startup output.
    short=tmp/'short.fasta';short.write_text('>short\nACGT\n')
    error_log=tmp/'full error log.txt'
    bad=subprocess.run([binary,'-i',str(short),'-o',str(tmp/'bad'),
                        '--log-file',str(error_log)],cwd=tmp,text=True,capture_output=True)
    assert bad.returncode==2
    assert 'Command executed:' in error_log.read_text()
    assert 'Error: template shorter than PDR length' in error_log.read_text()
    failed_live=terminal_run(command(tmp/'failed-live',['-i',str(short)]),expected=2)
    assert '\x1b[?1049l' in failed_live and 'Run failed: template shorter than PDR length' in failed_live
    interrupted=terminal_run(command(tmp/'interrupted'),expected=130,interrupt=True)
    assert '\x1b[?25h\x1b[?1049l' in interrupted
    fallback=subprocess.run(command(tmp/'invalid',['--console-mode','invalid']),cwd=tmp,text=True,capture_output=True)
    assert fallback.returncode==2
    fallback_log=(tmp/'dpro-error.log').read_text()
    assert '[FAILED] Configuration' in fallback_log and '--console-mode must be auto, live or plain' in fallback_log
    assert 'console_mode = auto' in Path(str(live)+'.args').read_text()
print('PASS: full stdout/stderr archives, live block collapse, terminal restoration, plain fallback and unchanged panels')
