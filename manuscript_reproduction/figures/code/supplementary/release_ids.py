"""Map archived figure IDs to the order of first citation in v9.2."""
FIGURE_IDS = {1: 5, 2: 4, 3: 1, 4: 3, 5: 2, 6: 6, 7: 7}

def release_tag(tag):
    if tag.startswith("S") and tag[1:].isdigit():
        return "S" + str(FIGURE_IDS[int(tag[1:])])
    return tag
