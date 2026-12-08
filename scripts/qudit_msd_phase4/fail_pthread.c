/* LD_PRELOAD fault-injection shim: forces pthread_create to fail with EAGAIN.
 * Used as a negative control to prove both Phase 4 exact certification engines
 * fail closed with a nonzero exit code and print no RESULT line when thread
 * creation fails.
 */
#include <errno.h>
#include <pthread.h>

int pthread_create(pthread_t *thread, const pthread_attr_t *attr,
                   void *(*start_routine)(void *), void *arg) {
    (void)thread;
    (void)attr;
    (void)start_routine;
    (void)arg;
    return EAGAIN;
}
