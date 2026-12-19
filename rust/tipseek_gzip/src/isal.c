// Use the installed ABI definitions, but keep ISA-L optional at runtime.
#include <dlfcn.h>
#include <isa-l/igzip_lib.h>
#include <stdio.h>
#include <stdlib.h>

static void (*init_stream)(struct inflate_state *);
static void (*reset_stream)(struct inflate_state *);
static int (*inflate_stream)(struct inflate_state *);

// Called once under Rust's OnceLock. Keep the library resident on success.
int ts_isal_available(void) {
    void *lib = dlopen("libisal.so.2", RTLD_NOW | RTLD_LOCAL);
    if (!lib) return 0;
    init_stream = dlsym(lib, "isal_inflate_init");
    reset_stream = dlsym(lib, "isal_inflate_reset");
    inflate_stream = dlsym(lib, "isal_inflate");
    if (init_stream && reset_stream && inflate_stream) return 1;
    dlclose(lib);
    return 0;
}

struct reader {
    FILE *file;
    struct inflate_state state;
    int finished;
    int failed;
    unsigned char input[1 << 20];
};

void *ts_isal_open(const char *path, const char *mode) {
    struct reader *r = calloc(1, sizeof(*r));
    if (!r) return NULL;
    r->file = fopen(path, mode);
    if (!r->file) {
        free(r);
        return NULL;
    }
    init_stream(&r->state);
    r->state.crc_flag = ISAL_GZIP;
    return r;
}

// Preserve unread bytes and the caller's output cursor across gzip members.
static void next_member(struct inflate_state *s) {
    unsigned char *in = s->next_in, *out = s->next_out;
    unsigned avail_in = s->avail_in, avail_out = s->avail_out;
    reset_stream(s);
    s->crc_flag = ISAL_GZIP;
    s->next_in = in;
    s->avail_in = avail_in;
    s->next_out = out;
    s->avail_out = avail_out;
}

int ts_isal_read(void *handle, void *buf, unsigned len) {
    struct reader *r = handle;
    struct inflate_state *s = &r->state;
    if (r->failed) return -1;
    s->next_out = buf;
    s->avail_out = len;
    while (s->avail_out) {
        if (!s->avail_in) {
            s->avail_in = fread(r->input, 1, sizeof(r->input), r->file);
            if (ferror(r->file)) goto fail;
            if (!s->avail_in && r->finished) break;
            s->next_in = r->input;
        }
        if (r->finished) {
            // gzip permits zero padding at member boundaries.
            while (s->avail_in && !*s->next_in) {
                ++s->next_in;
                --s->avail_in;
            }
            if (!s->avail_in) continue;
            next_member(s);
            r->finished = 0;
        }
        unsigned in = s->avail_in, out = s->avail_out;
        if (inflate_stream(s) != ISAL_DECOMP_OK) goto fail;
        if (s->block_state == ISAL_BLOCK_FINISH) {
            r->finished = 1;
        } else if (in == s->avail_in && out == s->avail_out) {
            // At EOF the decoder may still flush buffered output once.
            // No progress before a validated trailer means truncated input.
            goto fail;
        }
    }
    return (int)(len - s->avail_out);
fail:
    r->failed = 1;
    return -1;
}

int ts_isal_close(void *handle) {
    struct reader *r = handle;
    int result = fclose(r->file);
    free(r);
    return result;
}
