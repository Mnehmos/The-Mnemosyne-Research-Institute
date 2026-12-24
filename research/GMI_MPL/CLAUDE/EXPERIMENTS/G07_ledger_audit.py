"""G07 — MASTER_LEDGER.csv integrity audit (read-only; run with python -I)."""
import csv, json, re, sys, collections

path = sys.argv[1]
rows = list(csv.DictReader(open(path, encoding='utf-8', newline='')))
OUT = dict(n_rows=len(rows), columns=list(rows[0].keys()))
ids = [r['Master_ID'] for r in rows]
OUT['master_ids_unique'] = len(set(ids)) == len(ids)
OUT['master_ids_contiguous'] = ids == ['M-%04d' % i for i in range(1, len(ids) + 1)]
dup_orig = [k for k, v in collections.Counter((r['Source_ledger'], r['Original_ID']) for r in rows).items() if v > 1]
OUT['duplicate_(source,original_id)'] = dup_orig

# related rows resolve
idset = set(ids); origset = {r['Original_ID'] for r in rows}
dangling = []
for r in rows:
    for tok in re.split(r'[;,\s]+', r['Related_rows'].strip()):
        if not tok:
            continue
        if tok not in idset and tok not in origset:
            dangling.append((r['Master_ID'], tok))
OUT['related_rows_tokens_unresolved'] = dangling[:40]
OUT['n_related_unresolved'] = len(dangling)

# JSON parse and agreement
bad_json, mism = [], collections.Counter()
mismatch_examples = []
for r in rows:
    try:
        j = json.loads(r['Original_record_JSON'])
    except Exception as e:
        bad_json.append(r['Master_ID']); continue
    oid = j.get('ID') or j.get('Original_ID') or j.get('id')
    if oid is not None and str(oid) != r['Original_ID']:
        mism['ID'] += 1; mismatch_examples.append((r['Master_ID'], 'ID', oid, r['Original_ID']))
    if 'Title' in j and j['Title'] != r['Title']:
        mism['Title'] += 1
        if len(mismatch_examples) < 15: mismatch_examples.append((r['Master_ID'], 'Title', j['Title'][:60], r['Title'][:60]))
    st = j.get('Status')
    if st is not None and st != r['Inherited_status']:
        mism['Status'] += 1
        if len(mismatch_examples) < 15: mismatch_examples.append((r['Master_ID'], 'Status', st, r['Inherited_status']))
OUT['json_unparseable'] = bad_json
OUT['json_vs_column_mismatches'] = dict(mism)
OUT['mismatch_examples'] = mismatch_examples

# counts vs Final_Synthesis statements
cnt = collections.Counter(r['DD_evidence'] for r in rows)
OUT['rows_ledger_only_inherited'] = cnt['ledger row only (not re-derived in due diligence)']
OUT['synthesis_claim_334_of_377'] = (OUT['rows_ledger_only_inherited'], len(rows)) == (334, 377)
OUT['DD_class_counts'] = dict(collections.Counter(r['DD_class'] for r in rows))
OUT['by_program'] = dict(collections.Counter(r['Program'] for r in rows))
OUT['source_rowcount_vs_name'] = {s: n for s, n in collections.Counter(r['Source_ledger'] for r in rows).items()}
OUT['candidate_original_rows'] = [(r['Master_ID'], r['Original_ID'], r['Title'][:90]) for r in rows if r['DD_class'] == 'Candidate original']
OUT['invalid_rows'] = [(r['Master_ID'], r['Original_ID'], r['Title'][:90], r['DD_note'][:140]) for r in rows if r['DD_class'] == 'Invalid']
OUT['refuted_or_rejected_inherited'] = [(r['Master_ID'], r['Original_ID'], r['Inherited_status'], r['Title'][:70]) for r in rows
                                        if r['Inherited_status'] in ('REFUTED', 'REJECTED')]
OUT['open_questions'] = [(r['Master_ID'], r['Original_ID'], r['Title'][:90]) for r in rows if r['Claim_kind'] == 'open question']
# status/class tension: PROVED/VERIFIED inherited but DD Invalid
OUT['proved_but_invalid'] = [(r['Master_ID'], r['Inherited_status']) for r in rows
                             if r['DD_class'] == 'Invalid' and r['Inherited_status'] in ('PROVED', 'VERIFIED', 'DERIVED')]
# rows mentioning the six supplied reports' topics
keys = {'MPL25': r'MPL25|MPL-25', 'MPL19': r'MPL19', 'MPL21': r'MPL21', 'Memory/switching': r'switch|adaptive memory',
        'autocatalytic': r'autocatal|Perron'}
OUT['topic_hits'] = {k: [r['Master_ID'] for r in rows if re.search(v, r['Title'] + r['Statement'] + r['Report'], re.I)] for k, v in keys.items()}
json.dump(OUT, open(sys.argv[2], 'w'), indent=1)
for k in ['n_rows', 'master_ids_unique', 'master_ids_contiguous', 'duplicate_(source,original_id)', 'n_related_unresolved',
          'json_unparseable', 'json_vs_column_mismatches', 'rows_ledger_only_inherited', 'synthesis_claim_334_of_377',
          'DD_class_counts', 'source_rowcount_vs_name', 'candidate_original_rows', 'invalid_rows', 'proved_but_invalid', 'topic_hits']:
    print(k, '=', OUT[k])
print('related unresolved sample', OUT['related_rows_tokens_unresolved'][:15])
print('mismatch examples', OUT['mismatch_examples'][:10])
