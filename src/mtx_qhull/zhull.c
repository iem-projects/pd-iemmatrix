#include "zhull.h"

// defined at the end of this file
static void setTolerance(zhull_t *const zh);
static void removeCollocatedPoints(const zhull_t *const zh, list_t *list);
static int  findInitialTriangle(const zhull_t *const zh, const list_t list,
                                index_t *idx);
static void enlargeFlatHull(zhull_t *const zh);
static int  isHorizonClosed(const zhull_t *const zh, const index_t point_index,
                            const list_t horizon_fcts,
                            const list_t horizon_fcts_edges,
                            const list_t other_horizon_edges);
static void removeOutsidePoint(zhull_t *const zh, facet_t *const f,
                               const index_t point_index);
/*
 *  zhull
 *
 *  own qhull algorithm implementation
 *
 * Copyright (c) 2012, Franz Zotter
 * with friendly help from
 * IOhannes zmoelnig
 * IEM, Graz, Austria
 *
 * own Implementation after the QHULL algorithm
 * that is documented in
 * Barber, C.B., Dobkin, D.P., and Huhdanpaa, H.T.,
 * "The Quickhull algorithm for convex hulls," ACM Trans.
 * on Mathematical Software, 22(4):469-483, Dec 1996,
 * http://www.qhull.org
 *
 */

/* facets, memory things */

static void freeFacet(facet_t *facet)
{
  /*    printf("deleting facet %li\n",facet);
        printList(facet->corners);
        printList(facet->outsideset);
        printList(facet->insideset);
        printList(facet->neighbors);*/
  freeList(&(facet->corners));
  freeList(&(facet->outsideset));
  freeList(&(facet->insideset));
  freeList(&(facet->neighbors));
  free(facet);
}

static list_t appendNewFacets(zhull_t *const zh, const size_t num_facets)
{
  facet_t *new_facet;
  index_t  i;
  entry_t  e0 = entry_makeIndex(0);
  list_t   new_facets;

  new_facets = initConstantList(e0, num_facets);

  for (i = 0; i < getLength(new_facets); i++) {
    new_facet = (facet_t *)malloc(sizeof(facet_t));
    if (new_facet == 0) {
      break;
    }
    new_facet->neighbors              = emptyList();
    new_facet->corners                = emptyList();
    new_facet->outsideset             = emptyList();
    new_facet->insideset              = emptyList();
    new_facet->maxdistance            = 0;
    new_facet->farthest_outside_point = 0;
    //        printf("%li, %li\n", new_facet, entry_makePointer(new_facet));
    setEntry(new_facets, i, entry_makePointer(new_facet));
    //        printf("created facet %li\n",new_facet);
  }
  appendListToList(&(zh->facets), new_facets);
  return new_facets;
}

/* facets, interface */
/*entry_t getFacetCornerByIndex(const facet_t *facet,
  index_t index_corner) {
  if (facet!=0)
  return getEntry(facet->corners,
  index_corner%getLength(facet->corners));
  else
  return 0;
  }
  */

static facet_t *getFacetByIndex(const list_t facets, const index_t index)
{
  entry_t e = getEntry(facets, index);
  return ((facet_t *)entry_getPointer(&e));
}

index_t getTriangleCorner(const zhull_t *const zh, const index_t triangle_idx,
                          const index_t corner_idx)
{
  if (triangle_idx < getLength(zh->facets)) {
    entry_t e = getEntry(getFacetByIndex(zh->facets, triangle_idx)->corners,
                         corner_idx);
    return entry_getIndex(&e);
  } else {
    return 0;
  }
}

static facet_t *getFacetByPointer(const entry_t e)
{
  return (facet_t *)entry_getPointer(&e);
}

static void getHorizonEdgeByIndex(index_t *corners, const list_t horizon_fcts,
                                  const list_t  horizon_fcts_edges,
                                  const list_t  other_horizon_edges,
                                  const index_t index)
{
  index_t i =
      (index + getLength(horizon_fcts_edges)) % getLength(horizon_fcts_edges);

  entry_t e = getEntry(horizon_fcts_edges, i);

  facet_t *f = getFacetByIndex(horizon_fcts, i);
  index_t  j = entry_getIndex(&e);

  if (f == 0) {
    e          = getEntry(horizon_fcts_edges, i);
    corners[0] = entry_getIndex(&e);
    e          = getEntry(other_horizon_edges, i);
    corners[1] = entry_getIndex(&e);
  } else {
    e          = getEntry(f->corners, j);
    corners[0] = entry_getIndex(&e);
    if (getLength(f->corners) > 0) {
      e          = getEntry(f->corners, (j + 1) % getLength(f->corners));
      corners[1] = entry_getIndex(&e);
    } else {
      corners[1] = corners[0];
    }
  }
}

static void removeFacetByPointer(zhull_t *const zh, facet_t *const pointer)
{
  removeValueFromList(&(zh->facets), entry_makePointer(pointer));
  removeValueFromList(&(zh->facets_with_outsidepoints),
                      entry_makePointer(pointer));
  removeValueFromList(&(zh->facets_with_insidepoints),
                      entry_makePointer(pointer));
  freeFacet(pointer);
}

static void removeFacetByPointerList(zhull_t *const zh, const list_t pointers)
{
  index_t i;
  for (i = 0; i < getLength(pointers); i++) {
    removeFacetByPointer(zh, getFacetByIndex(pointers, i));
  }
}

static void removeFacetByIndex(zhull_t *const zh, const index_t index)
{
  removeFacetByPointer(zh, getFacetByIndex(zh->facets, index));
}

static void removeFacetByIndexList(zhull_t *const zh, const list_t indices)
{
  facet_t *f;
  index_t  i;
  for (i = 0; i < getLength(indices); i++) {
    entry_t e = getEntry(indices, i);
    f         = getFacetByIndex(zh->facets, entry_getIndex(&e));
    removeFacetByPointer(zh, f);
  }
}

static void freeFacets(zhull_t *const zh)
{
  unsigned int i;
  facet_t     *f;
  if (getLength(zh->facets) > 0) {
    for (i = 0; i < getLength(zh->facets); i++) {
      f = getFacetByIndex(zh->facets, i);
      //            printf("deleting facet %li\n",i);
      freeFacet(f);
    }
    freeList(&(zh->facets));
  }
}

void freeZhull(zhull_t *zh)
{
  if (zh != 0) {
    //        printf("free zhull\n");
    freeFacets(zh);
    freeList(&(zh->facets_with_insidepoints));
    freeList(&(zh->facets_with_outsidepoints));
    freeList(&(zh->used_pts));
    freePoints(&(zh->pts));
  }
}

// ***********************************
//
// interface

static line_t getLine(const zhull_t *const zh, const facet_t *const f,
                      const index_t corner)
{
  vector_t a, b;
  entry_t  e = getEntry(f->corners, (corner) % getLength(f->corners));
  a          = getPoint(zh->pts, entry_getIndex(&e));
  e          = getEntry(f->corners, (corner + 1) % getLength(f->corners));
  b          = getPoint(zh->pts, entry_getIndex(&e));
  return lineFromTwoPoints(a, b);
}

zhull_t zhullInitPoints(const float *x, const float *y, const float *z,
                        const size_t num_points)
{
  zhull_t zh;
  zh.pts                       = initPoints(x, y, z, num_points);
  zh.facets                    = emptyList();
  zh.facets_with_outsidepoints = emptyList();
  zh.facets_with_insidepoints  = emptyList();
  zh.used_pts                  = emptyList();
  return zh;
}

static void dividePointsBetweenNewFacets(zhull_t *const zh, const list_t assoc,
                                         const list_t new_facets)
{
  index_t  i, j;
  facet_t *f                       = 0;
  list_t   point_inside_facet_list = emptyList();
  float    d                       = -1.0f;
  entry_t  e;
  for (i = 0; i < getLength(assoc); i++) {
    freeList(&point_inside_facet_list);
    e       = getEntry(assoc, i);
    int idx = entry_getIndex(&e);
    for (j = 0; j < getLength(new_facets); j++) {
      f = getFacetByIndex(new_facets, j);
      d = distancePointPlane(getPoint(zh->pts, idx), f->plane);
      if (d > zh->tol) {
        break;
      } else if (d >= -zh->tol) {
        appendToList(&point_inside_facet_list, entry_makePointer(f));
      }
    }
    if (d > zh->tol) {
      appendToList(&(f->outsideset), e);
      if (notInList(entry_makePointer(f), zh->facets_with_outsidepoints)) {
        appendToList(&(zh->facets_with_outsidepoints), entry_makePointer(f));
      }
      if (f->maxdistance < d) {
        f->maxdistance            = d;
        f->farthest_outside_point = idx;
      }
    } else {
      if (getLength(point_inside_facet_list) > 0) {
        for (j = 0; j < getLength(point_inside_facet_list); j++) {
          f = getFacetByIndex(point_inside_facet_list, j);

          if (notInList(e, f->insideset)) {
            appendToList(&(f->insideset), e);
          }
        }
        appendListToList(&(zh->facets_with_insidepoints),
                         point_inside_facet_list);
        uniquefyListEntries(&(zh->facets_with_insidepoints));
      }
    }
  }
  freeList(&point_inside_facet_list);
}

static void zhullInitialFacets(zhull_t *zh)
{
  list_t  assoc      = emptyList();
  list_t  new_facets = emptyList();
  index_t i;
  index_t idx[3] = {0, 1, 2};
  list_t  list   = emptyList();
  if (getNumPoints(zh->pts) >= 3) {
    //      printf("initListFromTo: %d..%d\n", 0,getNumPoints(zh->pts)-1);
    assoc = initListFromTo(0, getNumPoints(zh->pts) - 1);
    //     printList(assoc);
    removeCollocatedPoints(zh, &assoc);
    if (findInitialTriangle(zh, assoc, idx))
      new_facets = appendNewFacets(zh, 2);
    else
      zh->used_pts = convexHull1d(zh, assoc);
    if (getLength(new_facets) == 2) {
      list                                    = initListIndex(idx, 3);
      getFacetByIndex(new_facets, 0)->corners = list;
      appendListToList(&(zh->used_pts), list);
      list = initListIndex(idx, 3);
      reverseList(&list);
      getFacetByIndex(new_facets, 1)->corners   = list;
      getFacetByIndex(new_facets, 0)->neighbors = initConstantList(
          entry_makePointer(getFacetByIndex(new_facets, 1)), 3);
      getFacetByIndex(new_facets, 1)->neighbors = initConstantList(
          entry_makePointer(getFacetByIndex(new_facets, 0)), 3);
      for (i = 0; i < 2; i++) {
        getFacetByIndex(new_facets, i)->plane = planeFromListedPoints(
            zh->pts, getFacetByIndex(new_facets, i)->corners);
        getFacetByIndex(new_facets, i)->outsideset  = emptyList();
        getFacetByIndex(new_facets, i)->insideset   = emptyList();
        getFacetByIndex(new_facets, i)->maxdistance = 0.0f;
        //printf("removing facests\n");
        //printList(getFacetByIndex(new_facets,i)->corners);
        removeValueListFromList(&assoc,
                                getFacetByIndex(new_facets, i)->corners);
      }
      //printf("dividePoints...");
      //printList(assoc);
      dividePointsBetweenNewFacets(zh, assoc, new_facets);
    }
    freeList(&new_facets);
    freeList(&assoc);
  }
}

static void printHorizonEdges(list_t *horizon_fcts, list_t *horizon_fcts_edges,
                              list_t *other_horizon_edges)
{
  index_t i;
  index_t c1[2];
  printf("horizon : ");
  printList(*horizon_fcts);
  printList(*horizon_fcts_edges);
  printList(*other_horizon_edges);
  printf("\n horizon edges: ");
  for (i = 0; i < getLength(*horizon_fcts_edges); i++) {
    getHorizonEdgeByIndex(c1, *horizon_fcts, *horizon_fcts_edges,
                          *other_horizon_edges, i);
    printf(", %lu->%lu", (unsigned long)c1[0], (unsigned long)c1[1]);
  }
  printf("\n");
}

static void sortHorizonEdges(list_t *horizon_fcts, list_t *horizon_fcts_edges,
                             list_t *other_horizon_edges)
{
  index_t i, j;
  entry_t ei;
  index_t c1[2];
  index_t c2[2];

  if (getLength(*horizon_fcts_edges) == 0) {
    return;
  }
  for (i = 0; i < getLength(*horizon_fcts_edges) - 1; i++) {
    getHorizonEdgeByIndex(c1, *horizon_fcts, *horizon_fcts_edges,
                          *other_horizon_edges, i);
    for (j = i + 1; j < getLength(*horizon_fcts_edges); j++) {
      getHorizonEdgeByIndex(c2, *horizon_fcts, *horizon_fcts_edges,
                            *other_horizon_edges, j);
      if ((c1[1] == c2[0]) && (c1[0] != c2[1])) {
        //found edge continuation w/o u-turn: swap positions
        ei = getEntry(*horizon_fcts, j);
        setEntry(*horizon_fcts, j, getEntry(*horizon_fcts, i + 1));
        setEntry(*horizon_fcts, i + 1, ei);
        ei = getEntry(*horizon_fcts_edges, j);
        setEntry(*horizon_fcts_edges, j, getEntry(*horizon_fcts_edges, i + 1));
        setEntry(*horizon_fcts_edges, i + 1, ei);
        ei = getEntry(*other_horizon_edges, j);
        setEntry(*other_horizon_edges, j,
                 getEntry(*other_horizon_edges, i + 1));
        setEntry(*other_horizon_edges, i + 1, ei);
        break;
      }
    }
    if (j == getLength(*horizon_fcts_edges)) {
      // edge continuation requires u-turn
      for (j = i + 1; j < getLength(*horizon_fcts_edges); j++) {
        getHorizonEdgeByIndex(c2, *horizon_fcts, *horizon_fcts_edges,
                              *other_horizon_edges, j);
        if (c1[1] == c2[0]) {
          //found edge continuation w/o return: swap positions
          ei = getEntry(*horizon_fcts, j);
          setEntry(*horizon_fcts, j, getEntry(*horizon_fcts, i + 1));
          setEntry(*horizon_fcts, i + 1, ei);
          ei = getEntry(*horizon_fcts_edges, j);
          setEntry(*horizon_fcts_edges, j,
                   getEntry(*horizon_fcts_edges, i + 1));
          setEntry(*horizon_fcts_edges, i + 1, ei);
          ei = getEntry(*other_horizon_edges, j);
          setEntry(*other_horizon_edges, j,
                   getEntry(*other_horizon_edges, i + 1));
          setEntry(*other_horizon_edges, i + 1, ei);
          break;
        }
      }
    }
  }
}

// facets are visible if the distance of the point exceeds mindist.
// returns 0 and leaves the hull as it is if the horizon isn't a closed loop
static int removeVisibleFacetsGetHorizonAndAvailablePoints(
    zhull_t *const zh, index_t point_index, facet_t *f, const float mindist,
    list_t *horizon_fcts, list_t *horizon_fcts_edges,
    list_t *other_horizon_edges, list_t *avail_points)
{

  index_t  j, k;
  facet_t *n;
  float    d;
  int      closed        = 0;
  list_t   visible_fcts  = emptyList();
  list_t   fcts_to_visit = emptyList();
  list_t   fcts_visited  = emptyList();
  //    list_t list_for_printing = emptyList();

  *avail_points        = emptyList();
  *horizon_fcts        = emptyList();
  *horizon_fcts_edges  = emptyList();
  *other_horizon_edges = emptyList();

  d = distancePointPlane(getPoint(zh->pts, point_index), f->plane);
  //    printf("distance %5.2f\n",d);
  appendToList(&fcts_to_visit, entry_makePointer(f));
  if (d > zh->tol) {
    while (getLength(fcts_to_visit) > 0) {
      // visiting only visible facets
      // horizon: edges to invisible or coincident neighbors
      f = getFacetByIndex(fcts_to_visit, 0);
      appendToList(&visible_fcts, entry_makePointer(f));
      appendListToList(avail_points, f->outsideset);
      appendListToList(avail_points, f->insideset);
      for (j = 0; j < getLength(f->neighbors); j++) {
        n = getFacetByIndex(f->neighbors, j);
        d = distancePointPlane(getPoint(zh->pts, point_index), n->plane);
        if (d > mindist) { // visit visible neighbors
          appendToList(&fcts_to_visit, entry_makePointer(n));
        } else { // horizon: coincident or invisible neighbors
          k = findValueInList(
              getEntry(f->corners, (j + 1) % getLength(f->corners)),
              n->corners);
          appendToList(horizon_fcts, entry_makePointer(n));
          appendToList(horizon_fcts_edges, entry_makeIndex(k));
          appendToList(other_horizon_edges,
                       entry_makeIndex(getNumPoints(zh->pts)));
        }
      }
      removeValueFromList(&fcts_to_visit, entry_makePointer(f));
      appendToList(&fcts_visited, entry_makePointer(f));
      removeValueListFromList(&fcts_to_visit, fcts_visited);
    }
    uniquefyListEntries(avail_points);
    sortHorizonEdges(horizon_fcts, horizon_fcts_edges, other_horizon_edges);
    closed = isHorizonClosed(zh, point_index, *horizon_fcts,
                             *horizon_fcts_edges, *other_horizon_edges);
    if (closed)
      removeFacetByPointerList(zh, visible_fcts);
    freeList(&visible_fcts);
    freeList(&fcts_to_visit);
    freeList(&fcts_visited);
    //printHorizonEdges(horizon_fcts,horizon_fcts_edges,other_horizon_edges);
  }
  return closed;
}

static void initNewFacets(zhull_t *zh, index_t point_index, list_t new_facets,
                          list_t horizon_fcts, list_t horizon_fcts_edges,
                          list_t other_horizon_edges)
{
  index_t  i, j;
  entry_t  entry_array[3];
  index_t  array[3];
  index_t  temp;
  entry_t  e;
  facet_t *f;

  //array[0]=entry_makeIndex(point_index);
  for (i = 0; i < getLength(new_facets); i++) {
    // corners
    getHorizonEdgeByIndex(array, horizon_fcts, horizon_fcts_edges,
                          other_horizon_edges, i);
    temp     = array[1];
    array[1] = array[0];
    array[0] = temp;

    array[2] = point_index;
    f        = getFacetByIndex(new_facets, i);
    //        printf("facets=%p\n", f);
    f->corners = initListIndex(array, 3);

    // neighbors
    // previous new neighbor
    j = (getLength(horizon_fcts) + i - 1) % getLength(horizon_fcts);
    entry_array[1] = getEntry(new_facets, j);
    // next new neighbor
    j              = (i + 1) % getLength(horizon_fcts);
    entry_array[2] = getEntry(new_facets, j);
    // old neighbor
    e = getEntry(horizon_fcts, i);
    if (entry_getPointer(&e) != 0) {
      e              = getEntry(horizon_fcts_edges, i);
      entry_array[0] = getEntry(horizon_fcts, i);
      setEntry(getFacetByIndex(horizon_fcts, i)->neighbors, entry_getIndex(&e),
               getEntry(new_facets, i));
    } else {
      // registering at new neighbor where there
      // is no old one: degenerate 2D case
      for (j = 0; j < getLength(horizon_fcts_edges); j++) {
        entry_t e1 = getEntry(horizon_fcts_edges, i);
        entry_t e2 = getEntry(horizon_fcts_edges, j);
        entry_t e3 = getEntry(other_horizon_edges, i);
        entry_t e4 = getEntry(other_horizon_edges, j);

        if (entry_equals(&e2, &e3) && entry_equals(&e1, &e4)) {
          break;
        }
      }
      entry_array[0]   = getEntry(new_facets, j);
      list_t neighbors = getFacetByIndex(new_facets, j)->neighbors;
      setEntry(neighbors, 0, getEntry(new_facets, i));
    }

    getFacetByIndex(new_facets, i)->neighbors = initList(entry_array, 3);

    // removing inside points at (potential) horizon facet if point index is one
    if (getFacetByIndex(horizon_fcts, i) != 0) {
      removeValueFromList(&(getFacetByIndex(horizon_fcts, i)->insideset),
                          entry_makeIndex(point_index));
      if (getLength(getFacetByIndex(horizon_fcts, i)->insideset) == 0) {
        removeValueFromList(
            &(zh->facets_with_insidepoints),
            entry_makePointer(getFacetByIndex(horizon_fcts, i)));
      }
    }

    // initializing normal vectors and lists
    getFacetByIndex(new_facets, i)->plane =
        planeFromListedPoints(zh->pts, getFacetByIndex(new_facets, i)->corners);

    //        printf("new facet %d ",findValueInList(getEntry(new_facets,i),zh->facets));
    //        printFacet(zh, getFacetByIndex(new_facets,i));
  }
}

static void makePyramidFacetsToHorizon(zhull_t *zh, index_t point_index,
                                       list_t horizon_fcts,
                                       list_t horizon_fcts_edges,
                                       list_t other_horizon_edges,
                                       list_t avail_points)
{
  list_t new_facets = appendNewFacets(zh, getLength(horizon_fcts_edges));
  //    printf("making new pyramid of %d facets\n",getLength(horizon_fcts_edges));
  initNewFacets(zh, point_index, new_facets, horizon_fcts, horizon_fcts_edges,
                other_horizon_edges);
  appendToList(&(zh->used_pts), entry_makeIndex(point_index));
  /*        printf("available points: ");
          printList(avail_points);
          printf("new facets : ");
          printList(new_facets);*/
  dividePointsBetweenNewFacets(zh, avail_points, new_facets);
  freeList(&new_facets);
}

static void appendExteriorPoints(zhull_t *zh)
{
  index_t  i;
  vector_t center            = initVector(0.0f, 0.0f, 0.0f);
  list_t   facet_delete_list = emptyList();
  facet_t *f;
  center = averageListedPoints(zh->pts, zh->used_pts);
  printf("central point\n");
  printVector(center);
  printf("\n");
  for (i = 0; i < getLength(zh->facets); i++) {
    f = getFacetByIndex(zh->facets, i);
    printf("distance of plane %lu, d=%5.2f\n", (unsigned long)i,
           distancePointPlane(center, f->plane));
    if (distancePointPlane(center, f->plane) > -0.5f) {
      appendToList(&facet_delete_list, entry_makePointer(f));
    }
  }
  printList(facet_delete_list);
  removeFacetByPointerList(zh, facet_delete_list);
  freeList(&facet_delete_list);
}

int calculateZHull(zhull_t *zh)
{
  index_t  fli = 0;
  index_t  pi;
  facet_t *f;
  int      cnt   = 0;
  int      maxit = getNumPoints(zh->pts);
  int      i, closed;
  float    mindist;
  list_t   horizon_fcts        = emptyList();
  list_t   horizon_fcts_edges  = emptyList();
  list_t   other_horizon_edges = emptyList();
  list_t   available_points    = emptyList();

  //    if (maxit>MAXIT)
  //        maxit=MAXIT;
  if (getNumPoints(zh->pts) != 0) {
    setTolerance(zh);
    zhullInitialFacets(zh);
    // all points are in one plane
    if ((getLength(zh->facets_with_insidepoints) > 0) &&
        (getLength(zh->facets_with_outsidepoints) == 0))
      enlargeFlatHull(zh);
    //printZhull(zh);
    while ((getLength(zh->facets_with_outsidepoints) > 0) && (cnt++ < maxit)) {
      //printf("//////////////// ITERATION %d ///////\n",cnt);
      fli %= getLength(zh->facets_with_outsidepoints);
      f  = getFacetByIndex(zh->facets_with_outsidepoints, fli);
      pi = f->farthest_outside_point;
      //printf("point %d\n",pi);
      // coplanar facets are replaced, too, which enlarges them; if this is
      // inconsistent because of rounding, other limits are tried
      for (i = 1, closed = 0; (i >= -1) && (!closed); i--) {
        mindist = -i * zh->tol;
        freeList(&horizon_fcts);
        freeList(&horizon_fcts_edges);
        freeList(&other_horizon_edges);
        freeList(&available_points);
        closed = removeVisibleFacetsGetHorizonAndAvailablePoints(
            zh, pi, f, mindist, &horizon_fcts, &horizon_fcts_edges,
            &other_horizon_edges, &available_points);
      }
      if (closed) {
        removeValueFromList(&available_points, entry_makeIndex(pi));
        makePyramidFacetsToHorizon(zh, pi, horizon_fcts, horizon_fcts_edges,
                                   other_horizon_edges, available_points);
      } else
        removeOutsidePoint(zh, f, pi);
      //            printZhull(zh);
      freeList(&horizon_fcts);
      freeList(&horizon_fcts_edges);
      freeList(&other_horizon_edges);
      freeList(&available_points);
      fli++;
    }
    //        appendExteriorPoints(zh);
  }
  return cnt;
}

void printZhull(const zhull_t *const zh)
{
  index_t fi;
#if 0
  list_t indices = emptyList();
  printf("zhull from %d points\n", getNumPoints(zh->pts));
  printf("facets with outsidepoints: ");
  indices=findValueListInList(zh->facets_with_outsidepoints,zh->facets);
  printList(indices);
  freeList(&indices);
  printf("facets with insidepoints: ");
  indices=findValueListInList(zh->facets_with_insidepoints,zh->facets);
  printList(indices);
  freeList(&indices);
#endif
  printf("zhull has %lu facets\n", (unsigned long)getLength(zh->facets));
  for (fi = 0; fi < getLength(zh->facets); fi++) {
    printf("facet %lu<%p>: ", (unsigned long)fi,
           getFacetByIndex(zh->facets, fi));
    printFacet(zh, getFacetByIndex(zh->facets, fi));
  }
}

void printFacet(const zhull_t *const zh, const facet_t *const f)
{
  list_t indices = emptyList();
  indices        = findValueListInList(f->neighbors, zh->facets);
  printf("plane: ");
  printPlane(f->plane);
  printf("\n");
  printf("corners: ");
  printList(f->corners);
  printf("outsideset: ");
  printList(f->outsideset);
  printf("insideset: ");
  printList(f->insideset);
  printf("neighbors: ");
  printList(indices);
  freeList(&indices);
  printf("pt %lu with maxdist %5.2f\n",
         (unsigned long)(f->farthest_outside_point), f->maxdistance);
}

// ***********************************
//
// points, lines, and planes: 0d, 1d, and 2d hulls

// relative to the largest coordinate, as rounding errors are
static void setTolerance(zhull_t *const zh)
{
  index_t i;
  int     j;
  zh->tol = 0.0f;
  for (i = 0; i < getNumPoints(zh->pts); i++)
    for (j = 0; j < 3; j++)
      zh->tol =
          fmaxf(zh->tol, TOL_DEGENERATE * fabsf(getPoint(zh->pts, i).c[j]));
}

static vector_t getListedPoint(const zhull_t *const zh, const list_t list,
                               const index_t i)
{
  entry_t e = getEntry(list, i);
  return getPoint(zh->pts, entry_getIndex(&e));
}

// 0d: of collocated points, only the one with the lowest index is kept
static void removeCollocatedPoints(const zhull_t *const zh, list_t *list)
{
  index_t i, j;
  for (i = 0; i < getLength(*list); i++)
    for (j = getLength(*list) - 1; j > i; j--)
      if (distancePointPoint(getListedPoint(zh, *list, i),
                             getListedPoint(zh, *list, j)) <= zh->tol)
        removeIndexFromList(list, j);
}

static index_t findFarthestPoint(const zhull_t *const zh, const list_t list,
                                 const vector_t from)
{
  index_t i, far = 0;
  for (i = 1; i < getLength(list); i++)
    if (distancePointPoint(from, getListedPoint(zh, list, i)) >
        distancePointPoint(from, getListedPoint(zh, list, far)))
      far = i;
  return far;
}

// 1d: the two outermost points of a line (one, if there is just one point)
list_t convexHull1d(const zhull_t *const zh, const list_t list)
{
  list_t hull = emptyList();
  if (getLength(list) > 0) {
    index_t a = findFarthestPoint(zh, list, getListedPoint(zh, list, 0));
    index_t b = findFarthestPoint(zh, list, getListedPoint(zh, list, a));
    appendToList(&hull, getEntry(list, a));
    if (a != b)
      appendToList(&hull, getEntry(list, b));
  }
  return hull;
}

// 2d: corners of the outline, counter-clockwise around the normal of the plane.
// starts at an outermost point and always proceeds to the point that has no
// others outside; of collinear points, to the farthest one
list_t convexHull2d(const zhull_t *const zh, const list_t list,
                    const plane_t plane)
{
  list_t        hull = emptyList();
  index_t       i, b;
  const index_t start =
      findFarthestPoint(zh, list, getListedPoint(zh, list, 0));
  index_t a = start;
  do {
    const vector_t pa = getListedPoint(zh, list, a);
    appendToList(&hull, getEntry(list, a));
    b = (a == 0) ? 1 : 0;
    for (i = 0; i < getLength(list); i++) {
      const vector_t p  = getListedPoint(zh, list, i);
      const vector_t pb = getListedPoint(zh, list, b);
      float          d;
      if ((i == a) || (i == b))
        continue;
      d = distancePointLineOnPlane(p, lineFromTwoPoints(pa, pb), plane);
      if ((d > zh->tol) || ((d >= -zh->tol) && (distancePointPoint(pa, p) >
                                                distancePointPoint(pa, pb))))
        b = i;
    }
    a = b;
  } while ((a != start) && (getLength(hull) < getLength(list)));
  return hull;
}

// first points that form a triangle, preferably no narrow one
static int findInitialTriangle(const zhull_t *const zh, const list_t list,
                               index_t *idx)
{
  index_t     i;
  float       min;
  list_t      ends = convexHull1d(zh, list);
  const float size = distancePointPoint(getListedPoint(zh, ends, 0),
                                        getListedPoint(zh, ends, 1));
  entry_t     e[3];
  freeList(&ends);
  if (getLength(list) < 3)
    return 0;
  for (min = 0.1f * size; min > 0.0f;
       min = (min > zh->tol) ? fmaxf(0.1f * min, zh->tol) : 0.0f) {
    const vector_t p0 = getListedPoint(zh, list, 0);
    for (i = 1; i < getLength(list); i++)
      if (distancePointPoint(p0, getListedPoint(zh, list, i)) > min)
        break;
    if (i == getLength(list))
      continue;
    e[0] = getEntry(list, 0);
    e[1] = getEntry(list, i);
    for (i = 1; i < getLength(list); i++) {
      e[2] = getEntry(list, i);
      if (!entry_equals(e + 1, e + 2) &&
          (distancePointLine(
               getListedPoint(zh, list, i),
               lineFromTwoPoints(
                   p0, getPoint(zh->pts, entry_getIndex(e + 1)))) > min)) {
        for (i = 0; i < 3; i++)
          idx[i] = entry_getIndex(e + i);
        return 1;
      }
    }
  }
  return 0;
}

// outline of points in the xy plane, counter-clockwise; empty if all of them are
// on one line
list_t calculateZHull2d(zhull_t *zh)
{
  index_t idx[3];
  list_t  hull = emptyList();
  list_t  points;
  if (getNumPoints(zh->pts) != 0) {
    setTolerance(zh);
    points = initListFromTo(0, getNumPoints(zh->pts) - 1);
    removeCollocatedPoints(zh, &points);
    if (findInitialTriangle(zh, points, idx))
      hull = convexHull2d(zh, points,
                          initPlane(initVector(0.0f, 0.0f, 1.0f),
                                    initVector(0.0f, 0.0f, 0.0f)));
    freeList(&points);
  }
  return hull;
}

// replaces both sides of the initial triangle by those of the 2d convex hull:
// a pyramid of zero height, whose horizon runs along the outline and back
static void enlargeFlatHull(zhull_t *const zh)
{
  facet_t     *f      = getFacetByIndex(zh->facets, 0);
  list_t       points = mergeLists(f->corners, f->insideset);
  list_t       hull   = convexHull2d(zh, points, f->plane);
  list_t       none   = emptyList();
  list_t       horizon_fcts, edge_ends = emptyList(), edge_starts = emptyList();
  index_t      i, apex = 0;
  const size_t n = getLength(hull);
  entry_t      e;

  for (i = 1; i < n; i++) {
    entry_t e1 = getEntry(hull, i);
    e          = getEntry(hull, apex);
    if (entry_getIndex(&e1) > entry_getIndex(&e))
      apex = i;
  }
  if (n >= 3) {
    for (i = n - 2; i > 0; i--) {
      appendToList(&edge_starts, getEntry(hull, (apex + i) % n));
      appendToList(&edge_ends, getEntry(hull, (apex + i + 1) % n));
    }
    for (i = 1; i <= n - 2; i++) {
      appendToList(&edge_starts, getEntry(hull, (apex + i + 1) % n));
      appendToList(&edge_ends, getEntry(hull, (apex + i) % n));
    }
    horizon_fcts = initConstantList(entry_makePointer(0), 2 * (n - 2));
    e            = getEntry(hull, apex);
    while (getLength(zh->facets) > 0)
      removeFacetByIndex(zh, 0);
    makePyramidFacetsToHorizon(zh, entry_getIndex(&e), horizon_fcts, edge_ends,
                               edge_starts, none);
    freeList(&horizon_fcts);
    freeList(&edge_starts);
    freeList(&edge_ends);
  }
  freeList(&hull);
  freeList(&points);
}

// the horizon must be one loop that passes every corner once, and the point
// must not be on any of its edges
static int isHorizonClosed(const zhull_t *const zh, const index_t point_index,
                           const list_t horizon_fcts,
                           const list_t horizon_fcts_edges,
                           const list_t other_horizon_edges)
{
  index_t      i, j, c1[2], c2[2];
  const size_t n = getLength(horizon_fcts_edges);
  for (i = 0; i < n; i++) {
    getHorizonEdgeByIndex(c1, horizon_fcts, horizon_fcts_edges,
                          other_horizon_edges, i);
    getHorizonEdgeByIndex(c2, horizon_fcts, horizon_fcts_edges,
                          other_horizon_edges, (i + 1) % n);
    if ((c1[1] != c2[0]) ||
        !(distancePointLine(getPoint(zh->pts, point_index),
                            lineFromTwoPoints(getPoint(zh->pts, c1[0]),
                                              getPoint(zh->pts, c1[1]))) >
          0.0f))
      return 0;
    for (j = i + 1; j < n; j++) {
      getHorizonEdgeByIndex(c2, horizon_fcts, horizon_fcts_edges,
                            other_horizon_edges, j);
      if (c1[0] == c2[0])
        return 0;
    }
  }
  return (n >= 3);
}

static void removeOutsidePoint(zhull_t *const zh, facet_t *const f,
                               const index_t point_index)
{
  entry_t e;
  removeValueFromList(&(f->outsideset), entry_makeIndex(point_index));
  e                         = getEntry(f->outsideset, 0);
  f->farthest_outside_point = entry_getIndex(&e);
  if (getLength(f->outsideset) == 0)
    removeValueFromList(&(zh->facets_with_outsidepoints), entry_makePointer(f));
}
