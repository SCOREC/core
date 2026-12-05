#ifndef MA_REPOSITION_H
#define MA_REPOSITION_H

#include "maMesh.h"
#include "ma.h"
#include "apfVectorElement.h"
#include <vector>

namespace ma {

class RepositionVertex
{
    public:
    RepositionVertex(Adapt* a);
    bool move(Entity* vertex, Vector target,
        const std::vector<Entity*>& others = std::vector<Entity*>());
    bool moveToImproveQuality(Entity* vertex);
    void moveToImproveShortEdges(Entity* vertex);
    bool improveQuality(Entity* tet);
    void cancel(Entity* vertex);
    apf::Up& getInvalid();

    private:
    Adapt* adapt;
    Mesh* mesh;
    Entity* vertex;
    Vector prevPosition;
    std::vector<Entity*> otherVerts;
    std::vector<Vector> otherPrevPositions;
    Upward adjacentElements;
    apf::Up invalid;
    apf::Up adjEdges;
    double worstQuality;
    double startingQuality;
    apf::MeshElement me;

    void findInvalid();
    void clearAdjCache();
    void addOtherVerts(const std::vector<Entity*>& others);
    Vector modelCenter();
    bool init(Entity* vertex);
    double findWorstShape(Vector position);
    double findShortestEdge(Vector position);
};

bool repositionVertex(Mesh* m, Entity* v,
    int max_iters, double initial_speed);

}

#endif
