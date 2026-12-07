/* LD_PRELOAD shim for negative-control testing: every pthread_create call fails with EAGAIN. */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <pthread.h>

int pthread_create(pthread_t *thread, const pthread_attr_t *attr,
                   void *(*start_routine)(void *), void *arg)
{
    (void)thread;
    (void)attr;
    (void)start_routine;
    (void)arg;
    return EAGAIN;
}
