/* Pause the real installer right after it makes its REVEL stage. */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

static void gate(const char *action) {
    const char *want = getenv("OG_ANNOTATION_GATE_ACTION");
    const char *marker = getenv("OG_ANNOTATION_GATE");
    if (!want || !marker || strcmp(action, want) != 0)
        return;
    char resume[4096];
    if (snprintf(resume, sizeof resume, "%s.resume", marker) >= (int)sizeof resume)
        abort();
    int fd = open(marker, O_WRONLY | O_CREAT | O_CLOEXEC, 0600);
    if (fd < 0 || close(fd) != 0)
        abort();
    for (int i = 0; i < 1500; i++) {
        if (access(resume, F_OK) == 0)
            return;
        usleep(10000);
    }
    abort();
}

static const char *basename_of(const char *path) {
    const char *slash = strrchr(path, '/');
    return slash ? slash + 1 : path;
}

int mkdir(const char *path, mode_t mode) {
    int (*real)(const char *, mode_t) = dlsym(RTLD_NEXT, "mkdir");
    int rc = real(path, mode);
    if (rc == 0 && strncmp(basename_of(path), ".revel.", 7) == 0)
        gate("mkdir");
    return rc;
}
