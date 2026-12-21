#include "maMesh.h"
#include "maAdapt.h"
#include "maLayer.h"
#include "maCoarsen.h"
#include "maCrawler.h"
#include "maLayerCollapse.h"
#include <pcu_util.h>

/* see maCoarsen.cc for the unstructured equivalent. */
namespace ma {

static void allowLayerToCollapse(Adapt* a)
{
  Mesh* m = a->mesh;
  for (int d = 0; d < m->getDimension(); ++d) {
    Iterator* it = m->begin(d);
    Entity* e;
    while ((e = m->iterate(it)))
      if (getFlag(a, e, LAYER))
        clearFlag(a, e, DONT_COLLAPSE);
    m->end(it);
  }
}

/* usually we would use markEntities for this,
   but this needs to be restricted to LAYER_BASE,
   and there is no DONT_COLLAPSE caching */
static long markBaseEdgesToCollapse(Adapt* a)
{
  Mesh* m = a->mesh;
  Iterator* it = m->begin(1);
  SizeField* sf = a->sizeField;
  long n = 0;
  Entity* e;
  while ((e = m->iterate(it)))
    if (getFlag(a, e, LAYER_BASE)) {
      if (sf->shouldCollapse(e)) {
        setFlag(a, e, COLLAPSE);
        ++n;
      }
    }
  m->end(it);
  return m->getPCU()->Add<long>(n);
}

struct CurveLocalizer : public Crawler
{
  CurveLocalizer(Adapt* a_, int r, apf::Migration* p):
    Crawler(a_->mesh)
  {
    a = a_;
    m = a->mesh;
    plan = p;
    tag = m->createIntTag("ma_curve_dest", 1);
    round = r;
  }
  int fight(int a, int b)
  {
    if (a == -1)
      return b;
    if (b == -1)
      return a;
    if (round % 2)
      return std::max(a,b);
    else
      return std::min(a,b);
  }
  int getVertDest(Entity* v)
  {
    if (!m->hasTag(v, tag))
      return -1;
    int dest;
    m->getIntTag(v, tag, &dest);
    return dest;
  }
  void setVertDest(Entity* v, int dest)
  {
    if (dest != -1)
      m->setIntTag(v, tag, &dest);
  }
  int getElemDest(Entity* e)
  {
    if (!plan->has(e))
      return -1;
    return plan->sending(e);
  }
  void setElemDest(Entity* e, int to)
  {
    if (to != -1)
      plan->send(e, to);
  }
  bool handleCheck(Entity* v)
  {
    if (getFlag(a, v, CHECKED))
      return false;
    setFlag(a, v, CHECKED);
    return true;
  }
  bool handle(Entity* v, int dest)
  {
    dest = fight(getVertDest(v), dest);
    setVertDest(v, dest);
    EntityArray elements;
    m->getAdjacent(v, m->getDimension(), elements);
    for (size_t i = 0; i < elements.getSize(); ++i) {
      int elemDest = fight(getElemDest(elements[i]), dest);
      setElemDest(elements[i], elemDest);
    }
    return handleCheck(v);
  }
  void begin(Layer& first)
  {
    getDimensionBase(a, 0, first);
    for (size_t i = 0; i < first.size(); ++i)
      setFlag(a, first[i], CHECKED);
    syncLayer(this, first);
  }
  void end()
  {
    clearFlagFromDimension(a, CHECKED, 0);
    m->destroyTag(tag);
  }
  Entity* crawl(Entity* v)
  {
    HasFlag p(a, CHECKED);
    Entity* ov = getOtherVert(m, v, p);
    if (!ov)
      return ov;
    bool ok = handle(ov, getVertDest(v));
    PCU_ALWAYS_ASSERT(ok);
    return ov;
  }
  void send(Entity* v, int to)
  {
    int dest = getVertDest(v);
    m->getPCU()->Pack(to, dest);
  }
  bool recv(Entity* v, int)
  {
    int dest;
    m->getPCU()->Unpack(dest);
    return handle(v, dest);
  }
  Adapt* a;
  Mesh* m;
  apf::Migration* plan;
  Tag* tag;
  int round;
};

static apf::Migration* planLayerCollapseMigration(Adapt* a, int d, int round)
{
  Mesh* m = a->mesh;
  apf::Migration* plan = new apf::Migration(m);
  CurveLocalizer cl(a, round, plan);
  Iterator* it = m->begin(1);
  Entity* e;
  while ((e = m->iterate(it)))
    if (getFlag(a, e, COLLAPSE) &&
        (m->getModelType(m->toModel(e)) == d)) {
      Entity* v[2];
      m->getDownward(e, 0, v);
      cl.handle(v[0], m->getPCU()->Self());
      cl.handle(v[1], m->getPCU()->Self());
    }
  m->end(it);
  crawlLayers(&cl);
  return plan;
}

static bool wouldEmptyParts(apf::Migration* plan)
{
  apf::Mesh* m = plan->getMesh();
  int self = m->getPCU()->Self();
  size_t sendingAway = 0;
  for (int i = 0; i < plan->count(); ++i)
    if (plan->sending(plan->get(i)) != self)
      ++sendingAway;
  bool wouldEmptyThisPart = (sendingAway == m->count(m->getDimension()));
  return m->getPCU()->Or(wouldEmptyThisPart);
}

static void migrateForLayerCollapse(Adapt* a, int d, int round)
{
  apf::Migration* plan = planLayerCollapseMigration(a, d, round);
  /* before looking for a fix, lets just detect if this ever happens */
  PCU_ALWAYS_ASSERT( ! wouldEmptyParts(plan));
  a->mesh->migrate(plan);
}

void localizeLayerStacks(Mesh* m) {
  Input* in = makeAdvanced(configureIdentity(m));
  Adapt* a = new Adapt(in);
  //mark layer bases
  findLayerBase(a);
  //mark all base layer edges for collapse so the localizer
  //will process their stacks
  Iterator* it = m->begin(1);
  Entity* e;
  while ((e = m->iterate(it)))
    if (getFlag(a, e, LAYER_BASE))
      setFlag(a, e, COLLAPSE);
  m->end(it);
  int round = 0;
  for (int d = 1; d < m->getDimension(); ++d)
    migrateForLayerCollapse(a,d,round);
  delete a;
  // cleanup input object and associated sizefield and solutiontransfer objects
  if (in->ownsSizeField)
    delete in->sizeField;
  if (in->ownsSolutionTransfer)
    delete in->solutionTransfer;
  delete in;
}

static void collapseLocalStacks(Adapt* a,
    int& skipCount,
    int& successCount,
    int& failureCount,
    int d)
{
  LayerCollapse c(a);
  Mesh* m = a->mesh;
  Input* in = a->input;
  Iterator* it = m->begin(1);
  Entity* e;
  while ((e = m->iterate(it)))
    if (getFlag(a, e, COLLAPSE) &&
        (m->getModelType(m->toModel(e)) == d)) {
      if (!c.setup(e)) {
        ++skipCount;
        continue;
      }
      if (c.apply(in->validQuality))
        ++successCount;
      else
        ++failureCount;
    }
  m->end(it);
}

/* usually we would use CavityOp for this,
   but migrating one element at a time to
   localize a stack takes way too long.
   Instead, we use our own localizing migration
   set up by a Crawler. */
static long collapseAllStacks(Adapt* a, int d)
{
  long allSuccesses = 0;
  int skipCount;
  int round = 0;
  do {
    migrateForLayerCollapse(a, d, round);
    skipCount = 0;
    int successCount = 0;
    int failureCount = 0;
    collapseLocalStacks(a, skipCount, successCount, failureCount, d);
    allSuccesses += successCount;
    ++round;
  } while (a->mesh->getPCU()->Or(skipCount));
  return a->mesh->getPCU()->Add<long>(allSuccesses);
}

bool coarsenLayer(Adapt* a)
{
  if ( ! a->hasLayer)
    return false;
  if ( ! a->input->shouldCoarsenLayer)
    return false;
  double t0 = pcu::Time();
  allowLayerToCollapse(a);
  findLayerBase(a);
  long count = markBaseEdgesToCollapse(a);
  if ( ! count)
    return false;
  PCU_ALWAYS_ASSERT(checkFlagConsistency(a,1,COLLAPSE));
  Mesh* m = a->mesh;
  long successCount = 0;
  /* LAYER_BASE is on surface only */
  for (int d = 1; d < m->getDimension(); ++d) {
    checkAllEdgeCollapses(a, d);
    findIndependentSet(a);
    successCount += collapseAllStacks(a, d);
  }
  double t1 = pcu::Time();
  print(m->getPCU(), "coarsened %li layer edges in %f seconds", successCount,t1-t0);
  clearFlagFromDimension(a, COLLAPSE, 0);
  clearFlagFromDimension(a, COLLAPSE, 1);
  resetLayer(a);
  return true;
}

}
