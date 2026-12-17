#!/usr/bin/env python3
"""Generate chapter 14 of wooldid_agent_guide.md (the messages chapter) from the ado.
Usage: gen_messages_chapter.py <ado> <out.md>            write the chapter
       gen_messages_chapter.py <ado> --check <guide.md>   exit 1 unless the guide holds exactly that chapter
(run_full.sh's sync component runs the check; after a message changes, write the chapter and
paste it over the guide's section 14)

A forward pass keeps a stack of the open blocks in each program, so every message is listed with
the conjunction of the if/else conditions that enclose it (loops and quietly/capture blocks add
nothing). An else branch shows the negation of the if (or if chain) it closes. A second pass finds
every call of each subprogram from another program and puts the conditions around the call (and,
up the call chain, around the caller's own calls) in front of the subprogram's own, joined with &;
the conditions of several calls are joined with |, and a call with no condition drops that part."""
import re, sys
ado=open(sys.argv[1],encoding="utf-8").read().split("\n")

def code_of(line):
    """the line with string literals and comments removed, for brace counting"""
    s=line
    if re.match(r'\s*\*', s): return ""
    s=re.sub(r'"[^"]*"', '""', s)
    s=re.sub(r'\s///?.*$', '', s)
    s=re.sub(r'/\*.*?\*/', '', s)
    return s

HEAD_IF=re.compile(r'\s*(?:\}\s*)?(else\s+)?if\s+(.*?)\s*\{\s*$')
HEAD_ELSE=re.compile(r'\s*(?:\}\s*)?else\s*\{\s*$')
INLINE_IF=re.compile(r'\s*(else\s+)?if\s+(.*?)\s+(?:(?:noi(?:sily)?|qui(?:etly)?|cap(?:ture)?|wooldid_lead)\s+)*(?:di|dis|display|local|c_local|exit|error)\b')
INLINE_ELSE=re.compile(r'\s*else\s+(?:(?:noi(?:sily)?|qui(?:etly)?|wooldid_lead)\s+)*(?:di|dis|display|local|c_local)\b')

def neg(conds):
    return " & ".join("not (" + c + ")" for c in conds)

# a program header: prog/program, with or without def/define (program drop/dir/list/describe are
# not headers)
PROG_HEAD=re.compile(r'\s*prog(?:ram)?\s+(?:def(?:ine)?\s+)?(?!(?:drop|dir|l|li|lis|list|de|des|desc|descr|descri|describ|describe)\b)([A-Za-z_][A-Za-z_0-9]*)')

prog=[None]*len(ado); ctx=[None]*len(ado); inl=[None]*len(ado)
cur=None; stack=[]; closed={}      # closed[depth] = conditions of the if-chain that just closed there
last_inline=None                   # conditions of the inline if-chain on the lines just above
for i,l in enumerate(ado):
    m=PROG_HEAD.match(l)
    if m: cur=m.group(1); stack=[]; closed={}; last_inline=None
    prog[i]=cur
    c=code_of(l)
    # the context a message on this line inherits: the open blocks BEFORE the line's own braces,
    # unless the line itself opens a branch (then the branch applies, handled below)
    mi=HEAD_IF.match(c) and HEAD_IF.match(re.sub(r'\s///?.*$', '', l).rstrip()); me=HEAD_ELSE.match(c)
    ml=re.match(r'\s*(\}*)', c); lead=len(ml.group(1))
    for _ in range(lead):
        if stack:
            e=stack.pop(); d=len(stack)
            closed[d]=e['chain'] if e['kind']=='if' else None
    d=len(stack)
    if mi or me:
        if (mi and mi.group(1)) or me:            # else-if / else: continues the chain closed at d
            prev=closed.get(d) or []
            if mi:
                cond=mi.group(2).strip(); chain=prev+[cond]
                shown=(neg(prev)+" & " if prev else "")+cond
            else:
                chain=None; shown=neg(prev) if prev else "(else branch of the preceding condition)"
            stack.append({'kind':'if' if mi else 'else','cond':shown,'chain':chain})
        else:
            cond=mi.group(2).strip()
            stack.append({'kind':'if','cond':cond,'chain':[cond]})
        closed.pop(d,None)
        ctx[i]=[e['cond'] for e in stack if e['cond']]
        continue
    ctx[i]=[e['cond'] for e in stack if e['cond']]
    # inline if / else on a message line
    mii=INLINE_IF.match(l); mie=INLINE_ELSE.match(l)
    if mii:
        cond=mii.group(2).strip()
        if mii.group(1) and last_inline:
            inl[i]=neg(last_inline)+" & "+cond; last_inline=last_inline+[cond]
        else:
            inl[i]=cond; last_inline=[cond]
    elif mie:
        prev=last_inline or closed.get(d)
        inl[i]=neg(prev) if prev else "(else branch of the preceding condition)"; last_inline=None
    elif c.strip():
        last_inline=None
    # any other braces on the line (loops, quietly {, capture noisily {, inline { })
    rest=c[ml.end():]
    net=rest.count('{')-rest.count('}')
    for _ in range(max(net,0)): stack.append({'kind':'other','cond':None,'chain':None})
    for _ in range(max(-net,0)):
        if stack: stack.pop()
    if net!=0 or lead: closed={k:v for k,v in closed.items() if k<=len(stack)}
    if re.match(r'\s*end\s*$', l): stack=[]; closed={}

def join_and(parts):
    parts=[p for p in parts if p]
    return " & ".join("(" + p + ")" if (" & " in p or " | " in p) and len(parts)>1 else p for p in parts)

def cond_for(i):
    return join_and(list(ctx[i] or []) + [inl[i]])

# Call sites. A call site of a program is a code line in a different program whose first command
# token, after optional capture/quietly/noisily prefixes and an optional inline "if <cond>" or
# "else", is that program's name. Its condition is the enclosing block conditions at that line
# plus the inline condition (an inline else shows the negation of the inline if on the code line
# above it). The caller's own caller conditions are composed on top, up the chain to wooldid, the
# entry point, which the user calls unconditionally.
# programs named wdx_* are the internal gtools-replacement helpers appended to the ado: their errors
# answer call shapes wooldid never makes, so they are neither call sites nor chapter rows
def internal(p): return p is not None and p.startswith("wdx_")
names=set(p for p in prog if p and not internal(p))
PFX=r'(?:(?:cap(?:ture)?|qui(?:etly)?|noi(?:sily)?)\s*:?\s+)*'
CMDS=r'(?:global|local|c_local|scalar|mat(?:rix)?|di|dis|display|exit|error|gen(?:erate)?|replace|drop|' \
     r'cap(?:ture)?|qui(?:etly)?|noi(?:sily)?|mata:?|[A-Za-z_0-9]*wooldid[A-Za-z_0-9]*)'
def nocomment(l): return re.sub(r'\s///?.*$', '', l)
logical=[]                          # (first physical line, raw text with comments removed)
i=0
while i < len(ado):
    j=i; parts=[]
    while True:
        parts.append(nocomment(ado[j]).rstrip())
        s=re.sub(r'"[^"]*"', '""', ado[j])
        if not re.match(r'\s*\*', s) and re.search(r'\s///', s) and j+1 < len(ado): j+=1
        else: break
    logical.append((i, " ".join(p.strip() if k else p for k,p in enumerate(parts))))
    i=j+1
def prev_inline_if(i):
    """condition chain of the inline if on the code line above physical line i, or None"""
    k=i-1
    while k >= 0 and not code_of(ado[k]).strip(): k-=1
    if k < 0 or prog[k] != prog[i]: return None
    m=re.match(r'\s*(?:\}\s*)?(else\s+)?if\s+(.*?)\s+'+CMDS+r'\b', nocomment(ado[k]))
    if not m or re.search(r'\{\s*$', code_of(ado[k])): return None
    if m.group(1):
        up=prev_inline_if(k)
        return (up or []) + [m.group(2).strip()]
    return [m.group(2).strip()]
sites={}                            # callee -> [(caller, condition at the site, physical line)]
for i,raw in logical:
    c=code_of(raw)
    if not c.strip() or prog[i] is None: continue
    head=r'\s*(?:\}\s*)?'+PFX+r'(?:(else\s+)?if\s+(.*?)\s+'+PFX+r'|(else)\s+'+PFX+r')?'
    hit=None
    for w in re.findall(r'[A-Za-z_0-9]+', c):
        if w in names and w != prog[i] and re.match(head+w+r'\b', c): hit=w; break
    if not hit: continue
    callee=hit; m=re.match(head+callee+r'\b', c); mr=re.match(head+callee+r'\b', raw)
    il=None
    if m.group(2) is not None:
        cond=mr.group(2).strip()
        if m.group(1):
            prev=prev_inline_if(i)
            il=(neg(prev)+" & " if prev else "(else branch of the preceding condition) & ")+cond
        else: il=cond
    elif m.group(3):
        prev=prev_inline_if(i)
        il=neg(prev) if prev else "(else branch of the preceding condition)"
    sites.setdefault(callee,[]).append((prog[i], join_and(list(ctx[i] or [])+[il]), i))
ENTRY="wooldid"
def caller_cond(p, seen=frozenset()):
    """the condition under which program p is reached, written with its callers' macro names;
    "" when some path reaches it unconditionally (or nothing calls it)"""
    if p == ENTRY or not sites.get(p): return ""
    terms=[]
    for q,sc,_ in sites[p]:
        if q in seen or q == p: continue
        t=join_and([caller_cond(q, seen|{p}), sc])
        if not t: return ""
        if t not in terms: terms.append(t)
    if not terms: return ""
    return " | ".join("(" + t + ")" if (" & " in t or " | " in t) and len(terms)>1 else t for t in terms)
_cc={}
def full_cond(i, fallback):
    # an empty own condition keeps the table's fallback text when a caller part is composed onto it
    p=prog[i]
    if p not in _cc: _cc[p]=caller_cond(p)
    own=cond_for(i)
    if _cc[p] and not own: own=fallback
    return join_and([_cc[p], own])

# a message printed as an SMCL paragraph ({p 0 4 2}...{p_end}, values kept whole in {bind:...})
# is listed with its words only
PARA=r'(?:\{p(?: [0-9]+)*\})?'
def unsmcl(s):
    s=re.sub(r'\{p(?: [0-9]+)*\}|\{p_end\}', '', s)
    return re.sub(r'\{bind:([^{}]*)\}', r'\1', s)
def body(l):
    s=l.strip()
    m=re.search(r'"'+PARA+r'((?:Caution|Note)[:\s].*)"\s*$', s)   # to the LAST quote: keeps embedded expression pieces
    if m: return unsmcl(m.group(1))
    m=re.search(r"local \S+ (.*)$", s); return m.group(1) if m else s
CAUT_FB='(unconditional at that point)'; ERR_FB='(see the preceding lines of the program)'
caut=[]; errs=[]
for i,l in enumerate(ado):
    if re.match(r'\s*\*', l) or internal(prog[i]): continue
    if re.search(r'\bdi(s|splay)?\b', l) and re.search(r'"'+PARA+r'(Caution|Note)[:\s]', l):
        caut.append((prog[i], full_cond(i, CAUT_FB), body(l)))
    elif re.match(r'\s*(?:(?:else\s+)?if\s+.*?\s+|else\s+)?local (wdbc`wdbncaut\'|wdpc`ncaut\'|imdegmsg)\s', l):
        caut.append((prog[i], full_cond(i, CAUT_FB), body(l)))
    elif re.search(r'\bc_local (wdb_save_l1|wdp_save_l[123])\s+"Caution:', l):
        caut.append((prog[i], full_cond(i, CAUT_FB), body(l)))
    elif re.search(r'\bdi(s|splay)?\s+as\s+err(or)?\b', l):
        # the string displayed, not a quoted piece of an inline if in front of it
        m=re.search(r'\bdi(?:s|splay)?\s+as\s+err(?:or)?\s+"([^"]*)"', l) or re.search(r'"([^"]*)"', l)
        b=unsmcl(m.group(1)) if m else l.strip()
        if b.startswith("Note") or b.startswith("Caution"): continue
        if b.strip() in ("", "x"): continue          # a blank line, or the mark of a failed replication
        errs.append((prog[i], full_cond(i, ERR_FB), b))
def esc(s): return s.replace("|","\\|").replace("\n"," ")
out=["## 14. Messages: every caution, note and error, with its trigger","",
"This chapter is generated from the program source. Each row gives the subprogram that prints the message, the condition under which it prints (the Stata expressions of every if and else block that encloses it, joined with &, as written in the source with wooldid's internal macro names; an early exit above the message is not shown), and the message text as written, with macros unexpanded (a name in backquotes is filled in at run time; a message assembled from several quoted pieces shows the pieces). When the subprogram is called only under a condition, the conditions around that call in its caller (and around the caller's own call, up to wooldid) come first, joined with & to the subprogram's own, written with the caller's macro names, so a local in the caller and the option of the subprogram that receives it can carry the same value under different names; a subprogram called from several places shows the conditions of those calls joined with |. That caller part says when the subprogram is reached at all: what a call passes in, such as part() or mode(), is not matched against the subprogram's own conditions, so a row can list call sites that never reach its message. Cautions never stop the run; errors do. Read the condition to learn what triggered a message you saw, and the message for what to do about it.","",
"### Cautions and notes","","| program | prints when | message |","|---|---|---|"]
for p,c,b in caut: out.append(f"| `{p}` | `{esc(c) or CAUT_FB}` | {esc(b)} |")
out+=["","### Errors and refusals","","Errors stop the run with a return code. A condition mentioning `safety` or `safetyinput` is one that `safety(off)` bypasses.","","| program | refuses when | message |","|---|---|---|"]
for p,c,b in errs: out.append(f"| `{p}` | `{esc(c) or ERR_FB}` | {esc(b)} |")
text="\n".join(out)
if sys.argv[2]=="--check":
    ok=text.strip() in open(sys.argv[3],encoding="utf-8").read()
    print("OK: the guide's messages chapter matches the program" if ok else
          "FAIL: the guide's messages chapter differs from the program; regenerate it (see the usage lines)")
    sys.exit(0 if ok else 1)
open(sys.argv[2],"w").write(text)
print("cautions:", len(caut), "errors:", len(errs), "words:", len(" ".join(out).split()))
