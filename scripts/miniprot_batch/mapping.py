"""Checked adaptations to the pinned, single-threaded miniprot mapping loop."""


def replace_once(text, source, replacement):
    if text.count(source) != 1:
        raise ValueError(f"unexpected miniprot source for {source!r}")
    return text.replace(source, replacement)


def profile_mapper(text):
    """Time contiguous phases. Refinement includes the second chaining pass."""
    text = replace_once(text, "struct mp_tbuf_s {", """extern uint64_t ts_now_ns(void);
uint64_t ts_phase_ns[4];

struct mp_tbuf_s {""")
    begin = text.index("mp_reg1_t *ts_map(")
    stop = text.index("\n}", begin)
    body = text[begin:stop]
    body = replace_once(body, "\t*n_reg = 0;", "\tuint64_t ts_start = ts_now_ns(), ts_end;\n\t*n_reg = 0;")
    for index, boundary in enumerate(("\tif (!(opt->flag & MP_F_NO_PRE_CHAIN)",
                                      "\tif (!(mp_dbg_flag & MP_DBG_NO_REFINE))",
                                      "\tif (!(opt->flag & MP_F_NO_ALIGN))",
                                      "\treturn reg;")):
        timer = (f"\tts_end = ts_now_ns(); ts_phase_ns[{index}] += ts_end - ts_start;"
                 + (" ts_start = ts_end;" if index < 3 else "") + "\n")
        body = replace_once(body, boundary, timer + boundary)
    return text[:begin] + body + text[stop:]


def prepare_v5(text):
    text = profile_mapper(text)
    start = text.index("static void mp_refine_reg(")
    end = text.index("\tradix_sort_mp64(a, a + n_a);", start)
    body = text[start:end]
    # The upstream combined sketch reserves bit 31 as the protein marker.
    # Keep its exact code for intervals outside the untagged coordinate range.
    body = replace_once(body, "\tnt = Kmalloc(km, uint8_t, ae - as);", """\
    if (ae - as <= INT32_MAX) {
        a = ts_refine_anchors(km, mi, opt, aa, l_aa, r->vid, as, ae, &n_a);
    } else {
    nt = Kmalloc(km, uint8_t, ae - as);""")
    return text[:start] + '#include "refine.h"\n' + body + "\t}\n" + text[end:]
