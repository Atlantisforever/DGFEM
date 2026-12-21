#include "InteractionFactory.h"
#include "Contact/ContactObjects.h"
#include "Binding/BindingObjects.h"
namespace DGFEM {
std::unique_ptr<InteractionObject> InteractionFactory::create(const std::string& k,const std::map<std::string,std::string>& o,int s,const std::vector<std::string>& d){
 auto opt=[&](const std::string& n,const std::string& v=""){auto i=o.find(n);return i==o.end()?v:i->second;};
 if(k=="SURFACE") return std::make_unique<Surface>(opt("NAME","Surface-1"),opt("TYPE","ELEMENT"),s,d);
 if(k=="SURFACE INTERACTION") return std::make_unique<SurfaceInteraction>(opt("NAME"),s,d);
 if(k=="CONTACT") return std::make_unique<GeneralContact>(opt("OP","NEW"),s,d);
 if(k=="CONTACT INCLUSIONS") return std::make_unique<ContactInclusion>(s,d);
 if(k=="CONTACT EXCLUSIONS") return std::make_unique<ContactExclusion>(s,d);
 if(k=="CONTACT PROPERTY ASSIGNMENT") return std::make_unique<ContactPropertyAssignment>(s,d);
 if(k=="CONTACT PAIR") return std::make_unique<ContactPair>(opt("INTERACTION"),s,d);
 if(k=="TIE") return std::make_unique<TieConstraint>(opt("NAME"),s,d);
 if(k=="RIGID BODY") return std::make_unique<RigidBodyConstraint>(opt("REF NODE"),opt("ELSET"),s,d);
 if(k=="COUPLING") return std::make_unique<CouplingConstraint>(opt("CONSTRAINT NAME"),s,d);
 if(k=="MPC") return std::make_unique<MPCConstraint>(s,d);
 if(k=="EQUATION") return std::make_unique<EquationConstraint>(s,d);
 if(k=="CONNECTOR SECTION") return std::make_unique<ConnectorSection>(opt("ELSET"),s,d);
#define CONTACT_SIMPLE(K,C) if(k==K) return std::make_unique<C>(s,d);
 CONTACT_SIMPLE("SURFACE BEHAVIOR",SurfaceBehavior) CONTACT_SIMPLE("FRICTION",Friction) CONTACT_SIMPLE("CONTACT DAMPING",ContactDamping) CONTACT_SIMPLE("COHESIVE BEHAVIOR",CohesiveBehavior) CONTACT_SIMPLE("DAMAGE INITIATION",DamageInitiation) CONTACT_SIMPLE("DAMAGE EVOLUTION",DamageEvolution) CONTACT_SIMPLE("DEBONDING",DebondingBehavior) CONTACT_SIMPLE("CONTACT CONTROLS",ContactControl) CONTACT_SIMPLE("CONTACT INITIALIZATION DATA",ContactInitializationData) CONTACT_SIMPLE("CONTACT MASS SCALING",ContactMassScaling) CONTACT_SIMPLE("CONTACT INTERFERENCE",ContactInterference) CONTACT_SIMPLE("CLEARANCE",ClearanceDefinition) CONTACT_SIMPLE("CONTACT OUTPUT",ContactOutput) CONTACT_SIMPLE("CONTACT PRINT",ContactPrint)
#define BIND_SIMPLE(K,C) if(k==K) return std::make_unique<C>(s,d);
 BIND_SIMPLE("KINEMATIC",KinematicCoupling) BIND_SIMPLE("DISTRIBUTING",DistributingCoupling) BIND_SIMPLE("UNIFORM",UniformCoupling) BIND_SIMPLE("CONNECTOR BEHAVIOR",ConnectorBehavior) BIND_SIMPLE("CONNECTOR ELASTICITY",ConnectorElasticity) BIND_SIMPLE("CONNECTOR FRICTION",ConnectorFriction) BIND_SIMPLE("CONNECTOR DAMAGE",ConnectorDamage) BIND_SIMPLE("CONNECTOR STOP",ConnectorStop) BIND_SIMPLE("CONNECTOR LOCK",ConnectorLock) BIND_SIMPLE("CONNECTOR DAMPING",ConnectorDamping) BIND_SIMPLE("CONNECTOR ACTUATION",ConnectorActuation) BIND_SIMPLE("BOUNDARY",BoundaryConstraint)
 return nullptr;
}
}

