def get_read_length_from_cigar(read):
    query_ops = {0, 1, 4, 5, 7, 8}
    return sum(length for (op, length) in read.cigartuples if op in query_ops)

def getListFromCigar(cigar):
    pos = 0
    cigar_listf = []
    for i in range(len(cigar)):
        if cigar[i].isalpha():
            if cigar[i] != 'I' and cigar[i] != 'D':
                cigar_listf.append((int(cigar[pos:i]), cigar[i]))
            elif cigar[i] == 'I':
                cigar_listf.append((int(cigar[pos:i]), 'M'))
            pos = i + 1
    merged_cigar_list = [cigar_listf[0]]
    j = 0
    for i in range(1, len(cigar_listf)):
        if cigar_listf[i][1] == cigar_listf[i - 1][1]:
            matches = merged_cigar_list[j][0] + cigar_listf[i][0]
            merged_cigar_list[j] = (matches, cigar_listf[i][1])
        else:
            merged_cigar_list.append(cigar_listf[i])
            j += 1
    return merged_cigar_list

def getStartingMismatch(cigar_listf):
    no_match = 0
    for i in range(len(cigar_listf)):
        bases, cigar_type = cigar_listf[i]
        if cigar_type != 'M':
            no_match += bases
        else:
            return (no_match, i)

def getClosingMismatch(cigar_listf):
    no_match, pos = getStartingMismatch(cigar_listf[::-1])
    return no_match, len(cigar_listf) - pos

def checkNoRepeatsASvsXS(AS, XS):
    if AS is None or XS is None:
        return 0
    if AS > 0 and AS >= XS:
        delta = 100.0 - (XS / float(AS) * 100)
        return round(delta)
    else:
        return 0

def sort_alignments(data, parameter):
    new_data = sorted(data, key=lambda x: x[parameter])
    return new_data

def select_valid_alignments(data, threshold):
    ret = []
    flag = True
    n = len(data)
    if n == 1:
        if data[0]["delta"] >= threshold:
            ret.append(data[0])
        return ret

    for i in range(n):
        if data[i]["delta"] < threshold:
            return ret

        if i == n - 1:
            ret.append(data[i])
            return ret

        if flag:
            if data[i]["chr"] == data[i + 1]["chr"]:
                ret.append(data[i])

            elif "chrV" in [data[i]["chr"], data[i + 1]["chr"]]:
                ret.append(data[i])
                flag = False
            else:
                ret.append(data[i])
                return ret
        else:
            if data[i]["chr"] == data[i+1]["chr"]:
                ret.append(data[i])
            else:
                ret.append(data[i])
                return ret


def select_valid_reads(data):
    total_mapped = sum(d['mapped_nt'] for d in data)
    real_len = data[0]['real_len']
    ratio = total_mapped / real_len if real_len > 0 else 0
    if ratio > 0.5:
        return data
    else:
        return []


def valid_tail(data, target_chr):
    if len(data) < 2:
        return []

    chrs = [x["chr"] for x in data]

    compact = [chrs[0]]
    for c in chrs[1:]:
        if c != compact[-1]:
            compact.append(c)

    if len(compact) == 3 and compact[-2] == "chrV" and compact[-1] == target_chr:
        return data
    else:
        return []
