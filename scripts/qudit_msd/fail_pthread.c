/*
 * Fault injection for the thread-creation check of the two engines: preloaded with LD_PRELOAD,
 * this replaces pthread_create by a function that always fails with EAGAIN.
 *
 * Build: gcc -std=c11 -O2 -Wall -Wextra -Werror -shared -fPIC fail_pthread.c -o fail_pthread.so
 */
#include <errno.h>
#include <pthread.h>

int pthread_create(pthread_t *thread, const pthread_attr_t *attr, void *(*start)(void *), void *arg)
{
    (void)thread;
    (void)attr;
    (void)start;
    (void)arg;
    return EAGAIN;
}
