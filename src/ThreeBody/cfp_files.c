#include <dirent.h>
#include <errno.h>
#include <string.h>

/* A CFP is shared by all interactions and frequencies of one J,p,T,Nmax.
   A bare interaction has no transformation associated with its CFP. */
int nuhamil_has_jacobi_op(const char *dir, const char *channel)
{
    DIR *ops = opendir(dir);
    if (!ops) return errno == ENOENT ? 0 : -1;
    int found = 0;
    errno = 0;
    struct dirent *entry;
    while ((entry = readdir(ops))) {
        const char *s = entry->d_name;
        size_t n = strlen(s);
        if (!strncmp(s, "UT_", 3) && strstr(s, "_bare_hw")) continue;
        if (n > 4 && !strcmp(s+n-4, ".bin") &&
            (strstr(s, "NNN-full_") || strstr(s, "NNN-ind_")) &&
            strstr(s, channel)) {
            found = 1;
            break;
        }
    }
    if (!found && errno) found = -1;
    closedir(ops);
    return found;
}
