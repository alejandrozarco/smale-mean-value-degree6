# Extract CERT_B64 by AST literal only; the downloaded script is never executed.
import ast,base64,zlib,json,sys
t=ast.parse(open(sys.argv[1],encoding='utf-8').read())
s=[ast.literal_eval(n.value) for n in t.body if isinstance(n,ast.Assign) and n.targets[0].id=='CERT_B64']
assert len(s)==1
raw=zlib.decompress(base64.b64decode(s[0])); c=json.loads(raw)
json.dump(c,open('cert.json','w'))
def d(x,k='',l=0):
    if l>4: return
    if isinstance(x,dict):
        print('  '*l+k,'dict',list(x)[:25])
        for q in list(x)[:14]: d(x[q],str(q),l+1)
    elif isinstance(x,list):
        print('  '*l+k,'list',len(x)); 
        if x: d(x[0],'[0]',l+1)
    else: print('  '*l+k,type(x).__name__,str(x)[:60])
print(len(raw)); d(c)
