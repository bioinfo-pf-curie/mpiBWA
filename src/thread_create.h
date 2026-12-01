#ifndef THREAD_CREATE_H
#define THREAD_CREATE_H

#include <pthread.h>

/* Abort the MPI job (or the process outside MPI) if a worker cannot start. */
void checked_pthread_create(pthread_t *thread, const pthread_attr_t *attr,
                            void *(*worker)(void *), void *arg);

#endif
