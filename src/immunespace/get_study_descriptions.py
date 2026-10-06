import requests

API_BASE = "https://immport.org/data/query/api/search/study?"
STUDY_ID = snakemake.wildcards[0]

url = (
    f"{API_BASE}"
    f"term={STUDY_ID}&fromRecord=0&pageSize=10&preTag=%3Cem%3E&postTag=%3C%2Fem%3E&format=json&sortFieldDirection=asc"
)

response = requests.get(url)
response.raise_for_status()
payload = response.json()

if payload['hits']['hits'][0]['_id'] != STUDY_ID:
    search_result_study_id = payload['hits']['hits'][0]['_id']
    print(f"ERROR: searched results {search_result_study_id} does not match original study {STUDY_ID}!")

search_hits = payload['hits']['total']['value']
if search_hits == 0:
    print(f"ERROR: no searched results for {STUDY_ID}")
    with open(snakemake.output[0], 'w') as f:
        print(f'brief description: zero search hits mapped {STUDY_ID} and cannot be resolved.', file=f)        

elif search_hits > 1:
    print("WARNING: multiple matching studies found!")
    num_hits = len(payload['hits']['hits'])
    hits_study_id = [ payload['hits']['hits'][i]['_id'] for i in range(0, 2) ]
    do_hits_match_study_id = [ i == STUDY_ID for i in hits_study_id  ]
    if do_hits_match_study_id.count(True) == 1:
        valid_description = payload['hits']['hits'][do_hits_match_study_id.index(True)]['_source']['brief_description']
    else:
        with open(snakemake.output[0], 'w') as f:
            print(f'brief description: multiple studies ({hits_study_id}) mapped {STUDY_ID} and cannot be resolved.', file=f)        
        exit(f"ERROR: multiple studies ({hits_study_id}) mapped {STUDY_ID} and cannot be resolved.")

elif search_hits == 1:
    print(f"SUCCESS: study {STUDY_ID} only had 1 hit on ImmPort")
    valid_description = payload['hits']['hits'][0]['_source']['brief_description']

# final output
with open(snakemake.output[0], 'w') as f:
    print('brief description: ', payload['hits']['hits'][0]['_source']['brief_description'], file=f)