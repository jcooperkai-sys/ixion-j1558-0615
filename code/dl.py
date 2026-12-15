"""Anonymous SQL against NOIRLab Data Lab."""
import subprocess,io,pandas as pd
def dl(q,t=300):
    for i in range(3):
        b=subprocess.run(['curl','-s','-m',str(t),'-G','https://datalab.noirlab.edu/query/query','-H','X-DL-AuthToken: anonymous.0.0.anon_access','--data-urlencode','sql='+q,'--data','ofmt=csv&async=false'],capture_output=True).stdout.decode(errors='replace')
        if b.strip() and 'rror' not in b[:200] and '<' not in b[:5]:
            try: return pd.read_csv(io.StringIO(b))
            except pd.errors.EmptyDataError: return pd.DataFrame()
    raise RuntimeError(b[:300])
