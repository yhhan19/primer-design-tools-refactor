from pathlib import Path
import subprocess,tempfile,sys
binary=str(Path(sys.argv[1]).resolve())
with tempfile.TemporaryDirectory() as tmp:
    out=Path(tmp)/'result';args=Path(str(out)+'.args')
    base=[binary,'--experimental','-i',str(Path(tmp)/'missing.fa'),'-o',str(out)]
    def run(extra):return subprocess.run(base+extra,text=True,capture_output=True)
    for flags in [['--off-target-mode','bad'],['--off-target-min-product','0'],['--off-target-min-product','1001'],['--off-target-max-product','0'],['--off-target-max-product','-1']]:
        r=run(flags);assert r.returncode and '--off-target-' in r.stderr,r.stderr
        assert not args.exists()
    r=run([]);saved=args.read_text()
    for setting in ['off_target_mode = paired','off_target_min_product = 1','off_target_max_product = 1000']:assert setting in saved
    for mode in ['single','paired']:
        r=run(['--off-target-mode',mode,'--off-target-min-product','50','--off-target-max-product','500'])
        expected=args.read_text().splitlines()[1:]
        assert 'Filter mode     : '+mode in r.stdout
        r=run(['--args',str(args)]);assert args.read_text().splitlines()[1:]==expected
print('PASS: paired off-target CLI defaults, validation, logging and saved settings')
