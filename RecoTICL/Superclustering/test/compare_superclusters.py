# python3 compare_superclusters.py <file> <module:process> ... : the first label is the reference
"""Superclusters of several producers in an EDM file, event by event: identical or not."""
import sys
from DataFormats.FWLite import Events, Handle

path, labels = sys.argv[1], sys.argv[2:]   # label = module:process
events = Events(path)
handles = {label: Handle("std::vector<std::vector<unsigned int> >") for label in labels}
n_events, n_sc, differ = 0, {l: 0 for l in labels}, {l: 0 for l in labels[1:]}
for event in events:
    n_events += 1
    sc = {}
    for label, handle in handles.items():
        module, process = label.split(":")
        event.getByLabel(module, "", process, handle)
        sc[label] = [tuple(s) for s in handle.product()]
        n_sc[label] += len(sc[label])
    for label in labels[1:]:
        differ[label] += sc[label] != sc[labels[0]]
print(f"{n_events} events")
for label in labels:
    extra = "" if label == labels[0] else f"   events different from {labels[0]}: {differ[label]}"
    print(f"  {label:45s} {n_sc[label]:5d} superclusters{extra}")
