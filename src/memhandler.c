
#include "../headers/memhandler.h"
#include <stdint.h>
/*
 * Copyright <2012> <Vincent Le Guilloux,Peter Schmidtke, Pierre Tuffery>
 * Copyright <2013-2018> <Peter Schmidtke, Vincent Le Guilloux>

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:
The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.
THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

 */
/*

## GENERAL INFORMATION
##
## FILE 					memhandler.h
## AUTHORS					P. Schmidtke and V. Le Guilloux
## LAST MODIFIED			28-11-08
##
## SPECIFICATIONS
##
##	This file implements a memory handler. Whenever you call 
##	my_bloc_malloc function, the allocated pointer will be 
##	stored in a hash table. Then, if a malloc fails, 
##	or if you call the my_exit function, all allocated variable 
##	will be freed if not NULL of course. Therefore, a bloc 
##	allocated by my_... functions MUST be freed by the my_free, 
##	or a double free error should appears.
##
##	REMEMBER: if you use my_malloc, you MUST use my_free. If you 
##	free a bloc allocated by my_(..), and if you call free_all at 
##	the end, a double free coprruption will occure.
##
## MODIFICATIONS HISTORY
##
##	28-11-08	(v)  Comments UTD
##	01-04-08	(v)  Added comments and creation of history
##	01-01-08	(vp) Created (random date...)
##	
## TODO or SUGGESTIONS
##

*/


/**< Pointer node of a chained list */

typedef struct ptr_node 
{
	struct ptr_node *next ; /**< next pointer node*/
	void *ptr ; /**< pointer to void*/

} ptr_node ;

/* All the allocated pointers, in a hash table: a pointer is in the chained list
   starting at ST_buckets[bucket_of(pointer)]. The table grows with the number
   of pointers, so that these lists stay short. */
static ptr_node **ST_buckets = NULL ;
static size_t ST_n_buckets = 0 ;	/* a power of 2, or 0 before the first allocation */
static size_t ST_n_ptr = 0 ;
#ifdef M_MEM_DEBUG
static FILE *ST_fdebug = NULL ;
#endif

static size_t bucket_of(void *bloc, size_t n_buckets) ;
static void grow_buckets(void) ;
static ptr_node* ptr_node_alloc(void *ptr) ;
static void add_bloc(void *bloc) ; 
static void remove_bloc(void *bloc) ;


/**
   ## FUNCTION: 
	my_malloc
  
   ## SPECIFICATION: 
	Allocate memory for a bloc of size s.
  
   ## PARAMETRES:
	@ size_t s : Size of the bloc to allocate
  
   ## RETURN:
	void *: Pointer to the allocated bloc
  
*/
void* my_malloc(size_t s)
{
	void *bloc = malloc(s) ;

	if(bloc == NULL) {
		fprintf(stderr, "! malloc failed in my_bloc_malloc. Programm will exit, as demanded.\n") ;
		my_exit() ;
	}

	#ifdef M_MEM_DEBUG
	if(ST_fdebug) fprintf(ST_fdebug, "> (M)Allocation success at: <%p>\n", bloc) ;
	#endif
	add_bloc(bloc) ;

	return bloc ;
}

/**
   ## FUNCTION: 
	my_calloc
  
   ## SPECIFICATION: 
	Allocate memory for nb bloc of size s using calloc standart function.
  
   ## PARAMETRES:
	@ size_t nb : Number of bloc to allocate
	@ size_t s  : Size of the bloc to allocate
  
   ## RETURN:
	void *: Pointer to the allocated bloc
  
*/
void* my_calloc(size_t nb, size_t s)
{
	void *bloc = calloc(nb, s) ;

	if(bloc == NULL){
		fprintf(stderr, "! malloc failed in my_bloc_malloc. Programm will exit, as demanded.\n") ;
		my_exit() ;
	}
	#ifdef M_MEM_DEBUG
	if(ST_fdebug) fprintf(ST_fdebug, "> (C)Allocation success at: <%p>\n", bloc) ;
	#endif
	add_bloc(bloc) ;

	return bloc ;
}

/**
   ## FUNCTION: 
	my_realloc
  
   ## SPECIFICATION: 
	Allocate memory for a bloc of size s using calloc standart function.
  
   ## PARAMETRES:
	@ size_t s : Size of the bloc to allocate
	@ int exit : Whether we exit the programm if malloc fails.
  
   ## RETURN:
	void *: Pointer to the allocated bloc
  
*/
void* my_realloc(void *ptr, size_t s)
{
	void *tmp = ptr ;
	ptr = realloc(ptr, s) ;

	if(ptr == NULL){
		fprintf(stderr, "! malloc failed in my_bloc_malloc. Programm will exit, as demanded.\n") ;
		my_exit() ;
	}
	else {
		if(tmp && tmp != ptr) {
		#ifdef M_MEM_DEBUG
			 if(ST_fdebug) fprintf(ST_fdebug, "> Realloc generates a new pointer: <%p> newly allocated at %p. \n", tmp, ptr) ;
		#endif

	/* If the newly allocated pointer is different from previou s
	   one, remove previous from the list and add new one. Else, 
	   ptr doesn't need to be added. */
			remove_bloc(tmp) ;
			add_bloc(ptr) ;
		}
	}

	return ptr ;
}


/**
   ## FONCTION: 
	ptr_node_alloc
  
   ## SPECIFICATION: 
	Allocate a simple chained node.
  
   ## PARAMETRES:
	@ void *ptr: Pointer
  
   ## RETURN:
	ptr_node*
  
*/
static ptr_node* ptr_node_alloc(void *ptr)
{
	ptr_node *node = (ptr_node *) malloc(sizeof(ptr_node)) ;

	if(node) {
		node->ptr = ptr ;
		node->next = NULL ;
	}
	else {
		fprintf(stderr, "! malloc failed in my_bloc_malloc. Programm will exit, as demanded.\n") ;
		my_exit() ;
	}
	
	return node ;
}


/**
   ## FUNCTION: 
	my_free
  
   ## SPECIFICATION: 
	Free memory for the given bloc, and remove this pointer from the list.
  
   ## PARAMETRES:
	@ void *bloc: Pointer to free.
  
   ## RETURN:
  
*/
void my_free(void *bloc) 
{
        
	if(bloc) {
	#ifdef M_MEM_DEBUG
		if(ST_fdebug) fprintf(ST_fdebug, "> (my_free) Freeing bloc <%p>!\n", bloc) ;
		fflush(ST_fdebug) ;
	#endif
 		remove_bloc(bloc) ;
		free(bloc) ;
	}
	else {
	#ifdef M_MEM_DEBUG
		if(ST_fdebug) fprintf(ST_fdebug, "! Cannot free a NULL variable!\n") ;
	#endif
	}

}

/**
   ## FUNCTION: 
	static add_bloc
  
   ## SPECIFICATION: 
	Add an allocated pointer (bloc) to the list ST_buckets. 

	This function is supposed to be called by my_malloc, my_calloc or my_realloc 
	functions only.
  
   ## PARAMETRES:
	@ void *bloc: The pointer to remove
  
   ## RETURN:
  
*/
static void add_bloc(void *bloc) 
{	
	#ifdef M_MEM_DEBUG
		if(!ST_fdebug) ST_fdebug = fopen("memory_debug.tmp", "w") ;
		if(ST_fdebug) fprintf(ST_fdebug, "> Adding bloc %p\n", bloc) ;
	#endif

	if(ST_n_ptr >= ST_n_buckets) grow_buckets() ;

	ptr_node *newn = ptr_node_alloc(bloc) ;
	size_t b = bucket_of(bloc, ST_n_buckets) ;
	newn->next = ST_buckets[b] ;
	ST_buckets[b] = newn ;
	ST_n_ptr += 1 ;
}

/* The list a pointer belongs to. Addresses are multiples of 16: multiplying by
   a large odd number spreads them over all the lists. */
static size_t bucket_of(void *bloc, size_t n_buckets)
{
	return (size_t) (((uint64_t) (uintptr_t) bloc * 0x9E3779B97F4A7C15ULL) >> 32) & (n_buckets - 1) ;
}

/* Double the number of lists, and move every pointer to its new one. */
static void grow_buckets(void)
{
	size_t i, n = ST_n_buckets ? 2 * ST_n_buckets : 1024 ;
	ptr_node **buckets = (ptr_node **) calloc(n, sizeof(ptr_node *)) ;

	if(!buckets) {
		if(ST_buckets) return ; /* the lists just get longer */
		fprintf(stderr, "! malloc failed in add_bloc while creating the list. Programm will exit.\n") ;
		my_exit() ;
	}

	for(i = 0 ; i < ST_n_buckets ; i++) {
		ptr_node *cur = ST_buckets[i] ;
		while(cur) {
			ptr_node *next = cur->next ;
			size_t b = bucket_of(cur->ptr, n) ;
			cur->next = buckets[b] ;
			buckets[b] = cur ;
			cur = next ;
		}
	}

	free(ST_buckets) ;
	ST_buckets = buckets ;
	ST_n_buckets = n ;
}

/**
   ## FUNCTION: 
	static remove_bloc
  
   ## SPECIFICATION: 
	Remove the given pointer (node) from the list ST_buckets. Donc free the
	memory.

	This function is supposed to be called by my_free function and not another.
  
   ## PARAMETRES:
	@ void *bloc: The pointer to remove.
  
   ## RETURN:	void
  
*/
static void remove_bloc(void *bloc)
{
	if(ST_buckets) {
		ptr_node **link = &ST_buckets[bucket_of(bloc, ST_n_buckets)] ;

		while(*link && (*link)->ptr != bloc) link = &(*link)->next ;

		if(*link) {
			ptr_node *found = *link ;
			*link = found->next ;
			free(found) ;
			ST_n_ptr -= 1 ;
			return ;
		}
	}

	#ifdef M_MEM_DEBUG
	if(ST_fdebug) fprintf(ST_fdebug, "Memhandler: <%p> not found!\n", bloc) ;
	#endif
}


int get_number_of_objects_in_memory(void){
    return((int)ST_n_ptr);
}

void print_number_of_objects_in_memory(void){
    if(ST_buckets) {
        printf("Having %d objects in memory\n",(int)ST_n_ptr);
    }
}

/**
   ## FUNCTION: 
	free_all 
  
   ## SPECIFICATION: 
	Free all pointers allocated and present in the list ST_buckets.
  
   ## PARAMETRES:	void
  
   ## RETURN: 	void
  
*/
void free_all(void) 
{
	size_t i ;

	for(i = 0 ; i < ST_n_buckets ; i++) {
		ptr_node *cur = ST_buckets[i] ;
		while(cur) {
			ptr_node *next = cur->next ;
 		#ifdef M_MEM_DEBUG
			if(ST_fdebug) fprintf(ST_fdebug, "> Freeing <%p>.\n", cur->ptr) ;
 		#endif
			free(cur->ptr) ;
			free(cur) ;
			cur = next ;
		}
	}

	free(ST_buckets) ;
	ST_buckets = NULL ;
	ST_n_buckets = 0 ;
	ST_n_ptr = 0 ;
}
 
/**
   ## FUNCTION: 
	my_exit
  
   ## SPECIFICATION: 
	Before exiting the programm, just free all allocated pointers (if any). This
	allows to exit the programme whenever one wants during the execution without
	dealing with memory allocation/desallocation.

	This implies to use my_malloc and my_free functions instead of standart
	functions. Only memory blocs allocated with those functions will be freed
	when my_exit is called.
  
   ## PARAMETRES:	void
  
   ## RETURN:	void
  
*/
void my_exit(void) 
{
	free_all() ;

	exit(1) ;
}

/**
   ## FUNCTION: 
	print_ptr_lst 
  
   ## SPECIFICATION: 
	Print allocated pointers stored in ST_buckets for debugging purpose.
  
   ## PARAMETRES:	void
  
   ## RETURN:	void
  
*/
void print_ptr_lst(void) 
{
	if(ST_n_ptr > 0) {
		size_t i ;
		ptr_node *cur ;
		fprintf(stdout, "\t==============\n\tLst of %d allocated ptr: \n", (int) ST_n_ptr) ;

		for(i = 0 ; i < ST_n_buckets ; i++)
			for(cur = ST_buckets[i] ; cur ; cur = cur->next)
				fprintf(stdout, "\t<%p>\n", cur->ptr) ;
	}
	else {
		fprintf(stdout, "\t! No bloc allocated yet...\n") ;
	}
}
